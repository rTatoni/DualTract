# SPDX-License-Identifier: MPL-2.0
"""Export a native, already corrected DSI Studio .sz with its processing record.

Run with the optional SciPy dependency in DualTract's models environment. DSI
Studio does the image conversion. Only source metadata are read here.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import nibabel as nib
import numpy as np

from .records import DSI_STEPS


def _digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _verify(metadata, image, bval, bvec):
    """Check the native grid and DSI Studio's LAS export against the LPS table."""
    table = metadata["b_table"]
    n = image.shape[-1]
    if (image.ndim != 4 or table.shape != (4, n) or n <= 3
            or not np.array_equal(metadata["dimension"].ravel(), image.shape[:3])
            or nib.aff2axcodes(image.affine) != ("L", "P", "S")
            or np.linalg.det(image.affine[:3, :3]) <= 0
            or not np.allclose(image.affine, metadata["trans"].reshape(4, 4), rtol=0, atol=1e-4)):
        raise ValueError("Expected a native LPS DSI Studio export")
    if (bval.shape != (n,) or not np.isfinite(bval).all() or not np.array_equal(bval, table[0])
            or bvec.shape != (n, 3) or not np.isfinite(bvec).all()
            or not np.allclose(bvec, table[1:].T * [1, -1, 1], atol=1e-5, rtol=0)):
        raise ValueError("DSI Studio export differs from source gradients")
    report = metadata["report"].tobytes().decode().rstrip("\0")
    if (f"distortions of {n} DWI were corrected using FSL eddy." not in report
            or "The bias field was corrected using b0 image." not in report):
        raise ValueError("Missing evidence of eddy and b0 bias correction")
    return report


def _fsl_vectors(table):
    # The verified image is LPS, so its axes match the source b_table.
    # FSL inverts the first component for a right-handed voxel basis.
    # Simply transposing the LAS sidecar would invert the wrong axis.
    return table[1:] * np.array([[-1.], [1.], [1.]])


def export(source, out, executable):
    from scipy.io import loadmat

    if source.suffix != ".sz" or not source.is_file():
        raise ValueError("Expected a DSI Studio .sz file")
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    local = out / "source.sz"
    shutil.copyfile(source, local)
    with gzip.open(local) as stream:
        metadata = loadmat(stream, variable_names=["dimension", "trans", "b_table", "report"])
    dwi, val, vec = (out / ("native" + ext) for ext in (".nii.gz", ".bval", ".bvec"))
    with (out / "export.log").open("xb") as log:
        subprocess.run([executable, "--action=rec", f"--source={local}", "--make_isotropic=0",
                        f"--save_nii={dwi}"], check=True, cwd=out, stdout=log,
                       stderr=subprocess.STDOUT, env={**os.environ, "HOME": str(out),
                                                      "QT_QPA_PLATFORM": "offscreen"})
    if _digest(source) != _digest(local):
        raise ValueError("Source changed during export")
    image = nib.load(dwi)
    directions = np.loadtxt(vec)
    report = _verify(metadata, image, np.loadtxt(val), directions)
    for i in range(image.shape[3]):
        volume = np.asarray(image.dataobj[..., i])
        if not np.isfinite(volume).all() or np.ptp(volume) == 0:
            raise ValueError(f"Invalid DWI volume {i}")
    (out / "source-report.txt").write_text(report + "\n")
    # Keep the original N x 3 file alongside the 3 x N FSL sidecar.
    vec.rename(out / "exported.bvec")
    np.savetxt(vec, _fsl_vectors(metadata["b_table"]), fmt="%.12g")
    files = dict(source_sz=local, dwi=dwi, bval=val, bvec=vec)
    record = dict(version=2, source_sz=local.name, frame="native_dwi", affine=image.affine.tolist(),
                  volume_count=image.shape[3], gradients="dsi_lps_to_fsl", corrections=DSI_STEPS,
                  bias_corrected=True, sha256={k: _digest(v) for k, v in files.items()})
    (out / "processing.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--dsi-studio", type=Path, required=True)
    args = parser.parse_args()
    export(args.source.resolve(), args.out.resolve(), args.dsi_studio.resolve(strict=True))
