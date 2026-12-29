# SPDX-License-Identifier: MPL-2.0
"""One shared preparation followed by isolated, sequential reconstructions."""
from copy import copy
from time import monotonic
from dataclasses import replace

from . import completion, fingerprints, preflight, recovery
from .alignment import align_branch
from .conversion import convert_dicom, select_dicom
from .correction import correct_raw
from .dicom_export import WRITTEN, export_branch, prepare_template
from .extended import extend
from .kul_tracking import run_kul
from .nifti import lesion_source, prepare_nifti, prior_treatments
from .private_run import case_identity, check_sources
from .protocol import PREPROCESSING
from .records import BranchResult
from .registration import HistoricalRegistration
from .tractseg import run_tractseg
from .workflow import UnifiedRun


def _missing_message(missing):
    return "Missing prerequisites for " + ", ".join(
        f"{stage} ({', '.join(names)})" for stage, names in missing.items()
    )


def _preflight(args, source):
    lesion = None
    if args.method in ("kul", "both"):
        lesion = "hdglio" if args.dicom else lesion_source(args.kul_anatomy)
    prior = prior_treatments(args.processing_record) if source == "preprocessed" else ()
    plan = preflight.inventory(args.protocol, source, protocol_path=args.config, lesion_source=lesion,
                               prior_treatments=prior,
                               alignment=args.align, export_template=args.export_template,
                               export_dicom=args.export_dicom)
    report = preflight.check(plan)
    missing = report.missing
    # A missing registration tool only affects results in the shared DWI frame.
    blocked = {stage.split(".")[0] for stage in missing if stage != "registration"}
    # A missing method-specific prerequisite must not suppress a viable sibling.
    fatal = bool(blocked) and (args.method != "both" or blocked not in ({"kul"}, {"tractseg"}))
    if fatal and not args.resume:
        raise RuntimeError(_missing_message(missing))
    return report, blocked, fatal


def _preparation_args(args, blocked):
    if "kul" in blocked:
        # Do not require extra anatomy or stage KUL inputs for a blocked method.
        args = copy(args)
        args.method = "tractseg"
        args.protocol = replace(args.protocol, method="tractseg")
    return args


def _prepare(args, run, report, selection):
    key = fingerprints.diffusion_key(args, report, selection)
    converted = None
    if args.dicom:
        run.shared.record(stage="conversion")
        converted = convert_dicom(args, run.shared, selection=selection, report=report,
                                  resume=run.resuming)
    if run.resuming:
        cached = recovery.diffusion(args, run, converted, key)
        if cached:
            return cached
        run.shared.retire("diffusion.complete.json", "work/correction", "work/preprocessed",
                          "work/extended")
        # Invalidate descendants even if the new run happens to emit identical bytes.
        for stage in (run.registration, *run.branches.values(), *run.inactive.values()):
            stage.restart()
        for stage in run.inactive.values():
            stage.record(state="not requested")
    if args.dicom:
        run.shared.record(stage="correction")
        exam = correct_raw(converted, run.shared, cores=args.cores,
                           pe_dir=args.pe_dir, readout=args.readout)
    else:
        exam = prepare_nifti(args, run, stage_anatomy_now=False)
    if args.preprocessing == "extended":
        exam = extend(exam, run.shared, args.protocol)
    return exam, completion.diffusion_record(run.shared, exam, key).commit()


def _summarize(result: BranchResult, branch, names, exam):
    method = branch.out.name
    if result.method != method or set(result.bundles) != set(names):
        raise ValueError(f"Unexpected {method} bundle set")
    space = result.source_space
    expected = {"native_dwi": exam.mean_b0, "native_t1": exam.native_t1}
    if (not space or space in ("unknown", "unresolved") or result.reference is None
            or (space in expected and result.reference != expected[space])):
        space = "unresolved"
    directory = branch.out / ("unresolved" if space == "unresolved" else "native")
    paths = {}
    for name in names:
        path = result.bundles[name]
        if (path.parent != directory or path.resolve() != path or not path.is_file()
                or not path.stat().st_size):
            raise ValueError(f"Missing or unexpected {method} output for {name}")
        paths[name] = str(path.relative_to(branch.out.parent))

    return {"space": space, "bundles": paths, "streamlines": branch.status.get("streamlines", {}),
            "frame_evidence": list(result.frame_evidence)}


def _publish_summary(branch, summary):
    space, paths, counts = summary["space"], summary["bundles"], summary["streamlines"]
    branch.record(state="unresolved" if space == "unresolved" else "complete", space=space,
                  outputs=paths, frame_evidence=summary["frame_evidence"])
    for name, path in paths.items():
        count = f" ({counts[name]} streamlines)" if name in counts else ""
        print(f"{branch.out.name} {name} [{space}] {path}{count}")


def _align(run, exam, report, results, summaries, failures, keys):
    registration = HistoricalRegistration(exam, run.registration, report.inventory.cores)
    registration_output = None
    run.record(stage="alignment", results=summaries, alignment="running")
    aligned = {}
    for method, branch in run.branches.items():
        if method in failures:
            branch.record(alignment="blocked")
            continue
        result = results[method]
        branch.record(state="running", stage="alignment", alignment="running")
        try:
            if result.source_space == "native_dwi":
                missing = run.status["missing"].get("registration")
                if missing:
                    run.registration.record(state="blocked", missing=missing)
                    raise RuntimeError(_missing_message({"registration": missing}))
                if run.registration.status["state"] == "failed":
                    raise RuntimeError("Shared DWI registration failed")
                if registration_output is None:
                    registration, registration_output = recovery.registration(run, registration, report)
            key = fingerprints.alignment_key(result, exam, report, keys[method], registration_output)
            cached = recovery.aligned(branch, result, registration, key) if run.resuming else None
            if cached:
                output, keys[method] = cached
            else:
                if run.resuming:
                    recovery.retire_alignment(branch)
                output = align_branch(result, branch, registration)
                keys[method] = completion.tracks_record(branch, output, key, aligned=True).commit()
            aligned[method] = output
            summaries[method]["aligned"] = branch.status["aligned"]
            print(f"{method} aligned tractograms in {branch.out / 'aligned'} (visual review required)")
        except Exception as exc:
            branch.record(state="failed", alignment="failed", error=type(exc).__name__)
            failures[method] = f"alignment failed, native files retained. {exc}"
    if run.registration.status["state"] == "pending":
        run.registration.record(state="not needed")
    run.record(alignment="failed" if failures else "complete")
    return aligned


def _export(run, exam, explicit, results, summaries, failures, report, keys):
    """Try every aligned route, retaining the results of earlier stages on failure."""
    run.record(stage="export", export="running")
    for method, branch in run.branches.items():
        if method not in results:
            branch.record(export="blocked")
    if not results:
        run.record(export="blocked")
        return
    try:
        if run.resuming and explicit is not None:
            run.shared.retire("work/export_template.dcm")
        template = prepare_template(exam, run.shared, explicit)
    except Exception as exc:
        for method in results:
            run.branches[method].record(state="failed", stage="export", export="failed",
                                        error=type(exc).__name__)
            failures[method] = f"export template failed, aligned files retained. {exc}"
        run.record(export="failed")
        return

    for method, result in results.items():
        branch = run.branches[method]
        branch.record(state="running", stage="export", export="running")
        try:
            key = fingerprints.export_key(method, template, report, keys[method])
            record = completion.export_record(branch, result, key)
            if run.resuming and record.verified():
                branch.record(export=WRITTEN, export_reused=True)
            else:
                if run.resuming:
                    recovery.retire_export(branch)
                export_branch(exam, branch, result, template)
                record.commit()
            summary = {"directory": f"{method}/dicom", "acceptance": "unverified"}
            summaries[method]["dicom"] = summary
            branch.record(state="complete", dicom=summary)
            print(f"{method} DICOM files written to {branch.out / 'dicom'}. "
                  "Receiving-system acceptance is unverified.")
        except Exception as exc:
            branch.record(state="failed", export="failed", error=type(exc).__name__)
            failures[method] = f"DICOM export failed, aligned files retained. {exc}"
    run.record(export="failed" if failures else WRITTEN)


def execute_unified(args) -> dict[str, BranchResult]:
    """Run only explicitly selected methods, returning their branch results."""
    if args.preprocessing not in PREPROCESSING:
        raise ValueError("Unsupported unified preprocessing profile")
    exporting = args.export_dicom or args.export_template is not None
    if args.export_template is not None and not args.export_template.is_file():
        raise ValueError("Missing --export-template file. Export is pending a matching T1 DICOM.")

    source = "dicom" if args.dicom else "raw" if args.raw else "preprocessed"
    report, blocked, fatal = _preflight(args, source)
    preparation = _preparation_args(args, blocked)
    selection = select_dicom(preparation) if args.dicom else None
    if args.resume:
        check_sources(preparation, selection)
    with UnifiedRun.locked(args.out, args.method, resume=args.resume,
                           case=case_identity(args, selection)) as run:
        if fatal:
            run.reset(method=args.method, state="failed", stage="preflight", missing=report.missing,
                      branches={name: "blocked" for name in run.branches})
            for branch in run.branches.values():
                branch.reset(state="blocked", stage="preflight")
            raise RuntimeError(_missing_message(report.missing))
        try:
            return _execute(args, run, source, preparation, selection, report, blocked, exporting)
        except KeyboardInterrupt:
            run.record(state="interrupted")
            raise


def _execute(args, run, source, preparation, selection, report, blocked, exporting):
    missing = report.missing
    pending = {"alignment": "pending", "export": "pending" if exporting else "not requested"}
    run.reset(method=args.method, state="running", stage="shared", source=source,
              preprocessing=args.preprocessing,
              cores=args.cores, bundles=args.bundles, missing=missing, **pending)
    timings = {name: branch.status.get("reconstruction_seconds") for name, branch in run.branches.items()}
    for branch in run.branches.values():
        branch.reset(state="pending", **pending)
    for branch in run.inactive.values():
        branch.reset(state="not requested")
    run.registration.reset(state="pending")
    run.shared.reset(state="running", stage="inputs", source=source, preprocessing=args.preprocessing)
    try:
        exam, diffusion = _prepare(preparation, run, report, selection)
        run.shared.record(state="complete", stage="prepared", corrections=exam.corrections)
    except Exception as exc:
        run.shared.record(state="failed", error=run.shared.status.get("error", type(exc).__name__))
        blocked_export = "blocked" if exporting else "not requested"
        for branch in run.branches.values():
            branch.record(state="blocked", blocked_by="shared", export=blocked_export)
        run.record(state="failed", error=type(exc).__name__, export=blocked_export,
                   branches={name: "blocked" for name in run.branches})
        raise

    run.record(stage="reconstruction")
    print(f"Native reconstruction in {run.out}.")
    results, summaries, failures, keys = {}, {}, {}, {}
    for method, branch in run.branches.items():
        if method in blocked:
            branch.record(state="failed", stage="preflight", missing=missing)
            failures[method] = _missing_message(missing)
            continue
        try:
            key = fingerprints.native_key(method, args, report, exam, diffusion)
            cached = recovery.native(branch, exam, args.bundles, key) if run.resuming else None
            if cached:
                result, keys[method] = cached
                if timings[method] is not None:
                    branch.record(reconstruction_seconds=timings[method])
            else:
                if run.resuming:
                    branch.restart(**pending)
                options = dict(bundles=tuple(args.bundles), protocol=args.protocol)
                started = monotonic()
                if method == "kul":
                    result = run_kul(exam, branch, subject=args.subject, session=args.session, **options)
                else:
                    result = run_tractseg(exam, branch, **options)
                branch.record(reconstruction_seconds=monotonic() - started)
            summary = _summarize(result, branch, args.bundles, exam)
            if summary["space"] == "unresolved":
                failures[method] = "coordinate frame unresolved, native output unavailable"
            elif not cached:
                keys[method] = completion.tracks_record(branch, result, key).commit()
            _publish_summary(branch, summary)
            results[method] = result
            summaries[method] = summary
        except Exception as exc:
            branch.record(state="failed", error=branch.status.get("error", type(exc).__name__))
            failures[method] = str(exc) or type(exc).__name__

    if args.align:
        results = _align(run, exam, report, results, summaries, failures, keys)
    if exporting:
        _export(run, exam, args.export_template, results, summaries, failures, report, keys)
    run.record(state="failed" if failures else "complete", results=summaries,
               branches={name: branch.status["state"] for name, branch in run.branches.items()})
    if failures:
        raise RuntimeError("\n".join(f"{name} failed: {error}" for name, error in failures.items()))
    return results
