# SPDX-License-Identifier: MPL-2.0
"""KUL diffusion modelling in the prepared DWI's native frame."""
from math import isfinite

from .correction import B0_MAX
from .protocol import KUL_TISSUES, Protocol
from .records import DSI_BIAS, KulModel, PreparedExam


def _check_shells(output, tissues):
    # mrinfo clusters the embedded gradients as used by MRtrix. Counting
    # distinct values in the exported bval file would count small deviations.
    try:
        shells = sorted(float(value) for value in output.split())
    except ValueError as exc:
        raise ValueError("Invalid MRtrix shell b-values") from exc
    if not shells or any(not isfinite(b) or b < 0 for b in shells):
        raise ValueError("Invalid MRtrix shell b-values")
    weighted = {b for b in shells if b > B0_MAX}
    if shells[0] > B0_MAX or len(weighted) < len(tissues) - 1:
        model = "three-tissue" if len(tissues) == 3 else "two-tissue"
        raise ValueError(f"KUL {model} MSMT-CSD requires b0 and at least "
                         f"{len(tissues) - 1} nonzero diffusion shell(s), found {shells}")
    return shells


def _prepare_dwi(exam: PreparedExam, branch, tissues, threads):
    source = exam.corrected_mif
    if not source.is_file() or not source.stat().st_size:
        raise ValueError("Expected a nonempty corrected diffusion MIF")
    output = branch.command("mrinfo", source, "-shell_bvalues", *threads, capture_stdout=True)
    shells = _check_shells(output, tissues)
    branch.record(shell_bvalues=shells, kul_bias="required" if exam.needs_kul_bias else "prior")

    # FWT recursively searches regular files. Keep only its inputs here,
    # including a self-contained copy even when bias correction was upstream.
    root = branch.work / "model"
    root.mkdir(mode=0o700)
    folder = root / "fwt"
    folder.mkdir(mode=0o700)
    dwi = folder / "dwi_preproc.mif"
    if exam.needs_kul_bias:
        branch.command("dwibiascorrect", "ants", source, dwi, *threads, outputs=[dwi])
        branch.record(kul_bias="applied")
    else:
        branch.command("mrconvert", source, dwi, *threads, outputs=[dwi])
    if dwi.resolve() != dwi or dwi.samefile(source):
        raise ValueError("Expected an independent KUL diffusion image")
    return dwi


def _fit(branch, dwi, tissues, threads, *, compact_b0=None):
    folder = dwi.parent
    root = folder.parent
    # FWT searches for *brain_mask*, *wmfod*, *_tensor* and *dwi_prep*.
    # The native images must not be named like registered T1 products.
    mask = folder / "brain_mask.mif"
    initial = mask if compact_b0 is None else root / "initial_mask.mif"
    branch.command("dwi2mask", dwi, initial, *threads, outputs=[initial])
    tensor_options = ()
    if compact_b0 is not None:
        # Compact .sz exports have zero-filled background. An unrestricted
        # log-signal fit produces NaNs there, and dwi2mask can fill b0 holes.
        branch.command("mrcalc", initial, compact_b0, "0", "-gt", "-mult", mask,
                       "-datatype", "bit", *threads, outputs=[mask])
        tensor_options = ("-mask", mask)
        branch.record(model_mask="brain and positive mean b0")

    # Dhollander always estimates three responses, even for a two-tissue fit.
    responses = {name: root / f"{name}.txt" for name in ("wm", "gm", "csf")}
    branch.command("dwi2response", "dhollander", dwi, *responses.values(), "-mask", mask,
                   *threads, outputs=responses.values())
    fods = {name: (folder if name == "wm" else root) / f"{name}fod.mif" for name in tissues}
    pairs = [arg for name in tissues for arg in (responses[name], fods[name])]
    branch.command("dwi2fod", "msmt_csd", dwi, "-mask", mask, *pairs, *threads,
                   outputs=fods.values())
    tensor = folder / "diffusion_tensor.mif"
    branch.command("dwi2tensor", dwi, tensor, *tensor_options, *threads, outputs=[tensor])

    expected = {dwi, mask, fods["wm"], tensor}
    if set(folder.iterdir()) != expected or any(path.resolve() != path for path in expected):
        raise ValueError("Unexpected or ambiguous KUL diffusion products for FWT")
    return KulModel(dwi, mask, fods["wm"], tensor, fods["csf"], fods.get("gm"))


def prepare_model(exam: PreparedExam, branch, *, protocol: Protocol) -> KulModel:
    """Fit the selected KUL model once, using the prepared MIF's gradient table."""
    if protocol.method not in ("kul", "both") or type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a KUL branch with a positive core budget")
    if protocol.kul_tissue_model not in KUL_TISSUES:
        raise ValueError("Unknown KUL tissue model")
    if "model" in branch.status:
        raise FileExistsError("KUL modelling requires a fresh workspace")
    tissues = KUL_TISSUES[protocol.kul_tissue_model]
    threads = ("-nthreads", str(protocol.cores))
    branch.record(state="running", stage="model", model="running",
                  tissue_model=protocol.kul_tissue_model)
    try:
        dwi = _prepare_dwi(exam, branch, tissues, threads)
        compact_b0 = exam.mean_b0 if DSI_BIAS in exam.corrections else None
        result = _fit(branch, dwi, tissues, threads, compact_b0=compact_b0)
    except Exception as exc:
        branch.record(state="failed", model="failed",
                      error=branch.status.get("error", type(exc).__name__))
        raise
    branch.record(model="complete")
    return result
