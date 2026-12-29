# SPDX-License-Identifier: MPL-2.0
"""Lossless HD-GLIO mask reorientation from FSL standard axes to the KUL T1."""
from pathlib import Path
import sys

import nibabel as nib
from nibabel.orientations import io_orientation, ornt_transform
import numpy as np


def native_masks(reference, folder):
    ref = nib.load(reference)
    target = io_orientation(ref.affine)
    for name, allowed in [('mask', [0, 1]), ('segmentation', [0, 1, 2])]:
        src = nib.load(folder / f'{name}.nii.gz')
        original = io_orientation(src.affine)
        native = src.as_reoriented(ornt_transform(original, target))
        if native.shape != ref.shape or not np.allclose(native.affine, ref.affine, atol=1e-4, rtol=0):
            raise ValueError(f'{name} does not match the T1 grid after axis reordering')
        data = np.asarray(native.dataobj)
        if not np.isin(data, allowed).all() or not data.any():
            raise ValueError(f'{name} has unexpected or empty labels')
        dest = folder / f'{name}_native.nii.gz'
        nib.save(nib.Nifti1Image(data.astype('uint8'), ref.affine), dest)
        back = nib.load(dest).as_reoriented(ornt_transform(target, original))
        if not np.array_equal(np.asarray(back.dataobj), np.asarray(src.dataobj)):
            raise ValueError(f'{name} voxel round trip failed')


if __name__ == '__main__':
    native_masks(Path(sys.argv[1]), Path(sys.argv[2]))
