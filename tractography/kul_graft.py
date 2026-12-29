# SPDX-License-Identifier: MPL-2.0
"""Virtual brain grafting with Ahmed Radwan and Stefan Sunaert's KUL_VBG."""

import os
from pathlib import Path

from .inputs import load_structural, same_grid
from .kul_anatomy import _copy_image, _labels, _script_directory, stage_anatomy, validate_mask
from .records import KulAnatomy, KulGraft


KUL_VBG_REVISION = "8ec6cee1cc15f222791d807c333daf2ff2483d78"


def _graft_environment():
    """Expose the bundled MINC Perl modules to recon-all's nu_correct."""
    home = os.environ.get("FREESURFER_HOME")
    if not home:
        return {}
    modules = Path(home) / "mni/share/perl5"
    if not (modules / "MNI/Startup.pm").is_file():
        return {}
    current = os.environ.get("PERL5LIB", "").split(os.pathsep)
    paths = [str(modules), *(p for p in current if p and p != str(modules))]
    return {"PERL5LIB": os.pathsep.join(paths)}


def _graft(anatomy, branch, participant, session, cores, graft_mask):
    if anatomy.frame not in ("native_t1", "t1_pre"):
        raise ValueError("Unknown graft reference frame")
    root = branch.work / "vbg"
    root.mkdir(mode=0o700)
    inputs = root / "inputs"
    inputs.mkdir()
    # VBG uses find -type f for the mask. Materialize even linked derivatives,
    # and validate the actual pair supplied to the script.
    _copy_image(anatomy.reference, inputs / "T1w.nii.gz")
    _copy_image(anatomy.mask, inputs / "mask.nii.gz")
    reference = load_structural(inputs / "T1w.nii.gz", "graft reference")
    if anatomy.frame == "native_t1":
        same_grid(reference, load_structural(anatomy.native_t1, "native T1"))
    validate_mask(inputs / "mask.nii.gz", reference)

    # At this revision -b picks the first T1w match (including contrast)
    # and -s forces a ses-01 filename. Explicit -a has no session suffix.
    subject = f"sub-{participant}"
    output = root / "output_VBG" / subject
    filled = output / f"{subject}_T1_nat_filled_brain.nii.gz"
    aparc = output / f"{subject}_aparc+aseg.nii.gz"
    with _script_directory(branch.work, names=("vbg",)) as cwd:
        work = cwd / "vbg"
        branch.command(
            "KUL_VBG.sh", "-S", participant, "-a", work / "inputs/T1w.nii.gz",
            "-l", work / "inputs/mask.nii.gz", "-z", "T1", "-t",
            "-o", work, "-m", work, "-n", cores, "-P", "1",
            cwd=cwd, outputs=[filled, aparc], env_overrides={**_graft_environment(),
                                                        "DUALTRACT_GRAFT_MASK": graft_mask},
        )
    for path in (filled, aparc):
        if path.resolve() != path:
            raise ValueError("Unexpected link in graft output")
        same_grid(load_structural(path, "graft output"), reference)

    parcellation = branch.work / "parcellation"
    parcellation.mkdir(mode=0o700)
    staged = stage_anatomy(parcellation, filled, {}, subject=participant, session=session)
    return KulGraft(participant, session, anatomy.frame, filled, aparc,
                    parcellation / "BIDS", staged["t1"])


def prepare_graft(anatomy: KulAnatomy, branch, *, protocol, subject=None, session=None) -> KulGraft:
    """Run VBG against the mask's own T1 and stage only the filled brain for MSBP."""
    participant, session = _labels(subject, session)
    if protocol.method not in ("kul", "both") or type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a KUL branch with a positive core budget")
    if "graft" in branch.status:
        raise FileExistsError("KUL grafting requires a fresh workspace")
    branch.record(state="running", stage="graft", graft="running",
                  kul_vbg_revision=KUL_VBG_REVISION, graft_mask=protocol.kul_graft_mask)
    try:
        result = _graft(anatomy, branch, participant, session, protocol.cores, protocol.kul_graft_mask)
    except Exception as exc:
        branch.record(state="failed", graft="failed",
                      error=branch.status.get("error", type(exc).__name__))
        raise
    branch.record(graft="complete", graft_frame=result.frame)
    return result
