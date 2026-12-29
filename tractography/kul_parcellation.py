# SPDX-License-Identifier: MPL-2.0
"""KUL handoff to Sébastien Tourbier's Multi-Scale Brain Parcellator."""
import csv
import io
import os
import shutil
from pathlib import Path

from .inputs import file_digest
from .kul_anatomy import _labels
from .preflight import MSBP_IMAGE, freesurfer_licence, rootless_kul
from .records import KulGraft, KulParcellation


def _budget(requested):
    # MSBP 1.1.1 reserves a host core and adds MultiProc and FreeSurfer
    # workers. Keep one pipeline worker and enforce even a one-CPU quota.
    host = os.cpu_count()
    if host == 1:
        # With zero participant slots the entry point waits forever.
        raise ValueError("MSBP v1.1.1 needs a host with at least two logical CPUs")
    available = host - 1 if host else 1
    if hasattr(os, "sched_getaffinity"):
        available = min(available, len(os.sched_getaffinity(0)))
    return min(requested, available)


def _mount(source, target, *, readonly=True):
    # Docker parses --mount as CSV even when invoked without a shell.
    fields = ["type=bind", f"src={source}", f"dst={target}"]
    if readonly:
        fields.append("readonly")
    buf = io.StringIO()
    csv.writer(buf).writerow(fields)
    return buf.getvalue().rstrip("\r\n")


def _stage(graft, work):
    participant, session = _labels(graft.participant, graft.session)
    subject = "sub-" + participant
    relative = Path(subject)
    prefix = subject
    if session:
        relative /= "ses-" + session
        prefix += "_ses-" + session

    root = work / "parcellation"
    bids = root / "BIDS"
    t1 = bids / relative / "anat" / f"{prefix}_T1w.nii.gz"
    if (graft.bids != bids or graft.staged_t1 != t1 or not t1.is_file()
            or t1.resolve() != t1 or t1.samefile(graft.filled_t1)
            or file_digest(t1) != file_digest(graft.filled_t1)):
        raise ValueError("Expected the isolated copy of the filled T1")
    if any(path != t1 and path not in t1.parents for path in bids.rglob("*")):
        raise ValueError("Unexpected content in parcellation BIDS tree")

    # The session reader in v1.1.1 looks up a T1 JSON even with validation
    # skipped. No acquisition metadata is copied to the synthetic image.
    (bids / "dataset_description.json").write_text(
        '{"Name":"KUL filled T1","BIDSVersion":"1.1.1"}\n', encoding="utf-8")
    t1.with_name(f"{prefix}_T1w.json").write_text("{}\n", encoding="utf-8")
    # The image's FS_LICENSE points here. Pre-create an empty mount point
    # so the parent bind can stay read-only and MSBP never copies the licence.
    (bids / "code").mkdir()
    (bids / "code/license.txt").touch(mode=0o600, exist_ok=False)

    output = root / "derivatives"
    output.mkdir(mode=0o700)
    return parcellation_paths(output, relative, prefix)


def parcellation_paths(output, relative, prefix):
    """Canonical MSBP and FreeSurfer products also required at FWT intake."""
    cmp = output / "cmp"
    fs = output / "freesurfer"
    anat = cmp / relative / "anat"
    mri = fs / prefix / "mri"
    result = KulParcellation(cmp, fs, anat / f"{prefix}_label-L2018_desc-scale3_atlas.nii.gz",
                             mri / "aparc+aseg.mgz")
    # The entry point can exit successfully after a child pipeline fails.
    # FWT opens siblings of both primary products by name.
    products = [result.scale3, result.aparc_aseg]
    products.extend(anat / f"{prefix}_{name}.nii.gz" for name in (
        "label-L2018_desc-scale1_atlas", "desc-aparcaseg_dseg", "desc-aseg_dseg",
        "desc-brain_mask", "desc-cmp_T1w"))
    products.extend(mri / name for name in (
        "aparc.a2009s+aseg.mgz", "wmparc.mgz", "brain.nii.gz", "brainmask.nii.gz"))
    return result, products


def _materialize_orig(output, relative, prefix):
    """Replace MSBP's known absolute /output_dir link only inside this run."""
    orig = output / "freesurfer" / prefix / "mri/orig/001.mgz"
    if not orig.is_symlink():
        return
    rel = Path("nipype") / relative / "anatomical_pipeline/segmentation_stage/mgz_convert/T1.mgz"
    source = output / rel
    if (orig.readlink() != Path("/output_dir") / rel or orig.parent.resolve() != orig.parent
            or source.resolve(strict=True) != source or not source.is_file() or not source.stat().st_size):
        raise ValueError("Unexpected MSBP orig link or missing local target")
    temp = orig.with_suffix(".local.mgz")
    with source.open("rb") as src, temp.open("xb") as dst:
        shutil.copyfileobj(src, dst)
    if file_digest(source) != file_digest(temp):
        raise ValueError("MSBP orig copy mismatch")
    temp.replace(orig)


def prepare_parcellation(graft: KulGraft, branch, *, protocol) -> KulParcellation:
    """Run one participant with just the staged input, licence and new derivatives."""
    if protocol.method not in ("kul", "both") or type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a KUL branch with a positive core budget")
    if "parcellation" in branch.status:
        raise FileExistsError("KUL parcellation requires a fresh workspace")
    cores = _budget(protocol.cores)
    fs_cores = max(1, cores - 1)
    branch.record(state="running", stage="parcellation", parcellation="running",
                  msbp_image=MSBP_IMAGE, msbp_cores=cores, freesurfer_cores=fs_cores)
    try:
        licence = freesurfer_licence()
        if licence is None:
            raise ValueError("A readable FreeSurfer licence is required for MSBP")
        result, products = _stage(graft, branch.work)
        licence_mount = _mount(licence, "/bids_dir/code/license.txt")
        if rootless_kul():
            engine = ["kul-container", "multiscalebrainparcellator", "run",
                      graft.bids, result.cmp.parent]
            env = {"FS_LICENSE": str(licence), "DUALTRACT_KUL_WORK": str(branch.work),
                   "DUALTRACT_KUL_CORES": str(cores)}
            branch.record(runtime="rootless")
        else:
            engine = [
                "docker", "run", "--rm", "--pull=never", "--network=none",
                "--user", f"{os.getuid()}:{os.getgid()}", "--env", "HOME=/tmp",
                "--workdir", "/output_dir", "--cpus", cores, "--mount", _mount(graft.bids, "/bids_dir"),
                "--mount", licence_mount, "--mount", _mount(result.cmp.parent, "/output_dir", readonly=False),
                MSBP_IMAGE,
            ]
            env = {}
        branch.command(
            *engine, "/bids_dir", "/output_dir", "participant",
            "--participant_label", graft.participant,
            "--multiproc_number_of_cores", 1, "--fs_number_of_cores", fs_cores,
            "--thalamic_nuclei", "--hippocampal_subfields", "--brainstem_structures",
            "--skip_bids_validator", outputs=products, private_args=(licence_mount,), env_overrides=env,
        )
        relative = graft.staged_t1.parent.parent.relative_to(graft.bids)
        _materialize_orig(result.cmp.parent, relative, "_".join(relative.parts))
        if any(path.resolve() != path for path in products):
            raise ValueError("Unexpected link in parcellation products")
    except Exception as exc:
        branch.record(state="failed", parcellation="failed",
                      error=branch.status.get("error", type(exc).__name__))
        raise
    branch.record(parcellation="complete")
    return result
