# SPDX-License-Identifier: MPL-2.0
"""Small synthetic interoperability check, with no external acquisitions."""
from pathlib import Path
import os
import tempfile
import subprocess

import nibabel as nib
import numpy as np


def check_kul_session(folder):
    for session in ['01', '02']:
        anatomy = folder / f'BIDS/sub-Test/ses-{session}/anat'
        anatomy.mkdir(parents=True)
        (anatomy / 'input_T1w.nii.gz').touch()
    stub = folder / 'N4BiasFieldCorrection'
    stub.write_text('#!/bin/sh\necho "$@" >> "$PWD/called"\n')
    stub.chmod(0o700)
    env = {**os.environ, "PATH": f"{folder}:{os.environ['PATH']}", "TERM": "dumb"}
    subprocess.run(["KUL_anat_biascorrect.sh", "-p", "Test", "-s", "02"], env=env,
                   cwd=folder, check=True, stdout=subprocess.DEVNULL, timeout=30)
    calls = (folder / 'called').read_text().splitlines()
    if len(calls) != 1 or 'ses-02/anat/input_T1w.nii.gz' not in calls[0] or 'ses-01' in calls[0]:
        raise RuntimeError('KUL bias correction session selection failed')
    print("Synthetic two-session KUL check passed with a mock N4 command.")


def main():
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        check_kul_session(folder)
        reference = nib.Nifti1Image(np.ones((10, 10, 10), dtype=np.uint8), np.eye(4))
        reference.header.set_xyzt_units("mm")
        nib.save(reference, folder / "mask.nii.gz")
        tracks = nib.streamlines.Tractogram(
            [np.array([[2, 3, 3], [4, 3, 3], [6, 3, 3]], dtype="float32")],
            affine_to_rasmm=np.eye(4))
        nib.streamlines.save(tracks, str(folder / "in.tck"))
        subprocess.run(["scil_tractogram_filter_by_roi", "-f", "--reference", "mask.nii.gz",
                        "in.tck", "out.tck", "--drawn_roi", "mask.nii.gz", "any", "include"],
                       cwd=folder, check=True, timeout=60)
        if len(nib.streamlines.load(str(folder / "out.tck")).streamlines) != 1:
            raise RuntimeError("Scilpy synthetic ROI check failed")
        subprocess.run(["mrconvert", "mask.nii.gz", "mask.mif", "-quiet"], cwd=folder, check=True)
        subprocess.run(["mrconvert", "mask.mif", "back.nii.gz", "-quiet"], cwd=folder, check=True)
        subprocess.run(["fslmaths", "back.nii.gz", "-bin", "binary.nii.gz"], cwd=folder, check=True)
        result = nib.load(folder / "binary.nii.gz")
        np.testing.assert_array_equal(result.get_fdata(), reference.get_fdata())
        np.testing.assert_allclose(result.affine, reference.affine, atol=1e-5)
        print("Synthetic Scilpy ROI and MRtrix/FSL round trip passed.")


if __name__ == '__main__':
    main()
