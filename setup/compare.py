# SPDX-License-Identifier: MPL-2.0
"""Measure and plot saved native CSTs without invoking either reconstruction."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import nibabel as nib
import numpy as np


SIDES = ('left', 'right')
COLORS = ('#49e3ed', '#ffb464')


def reference(exam):
    return exam / 'shared/work/preprocessed/mean_b0.nii.gz'


def metrics(path, ref, temp):
    tck = nib.streamlines.load(str(path))
    tracks = tck.streamlines
    if not len(tracks) or int(tck.header['count']) != len(tracks):
        raise ValueError(f'Bad TCK count in {path}')
    grid = nib.load(ref)
    inv = np.linalg.inv(grid.affine)
    lengths = []
    for line in tracks:
        coords = nib.affines.apply_affine(inv, line)
        length = np.linalg.norm(np.diff(line, axis=0), axis=1).sum()
        if (not np.isfinite(coords).all() or length <= 0 or np.any(coords < -0.5)
                or np.any(coords > np.array(grid.shape) - 0.5)):
            raise ValueError(f'Invalid streamline in {path}')
        lengths.append(length)
    subprocess.run(['tckmap', path, temp, '-template', ref, '-precise', '-datatype', 'float32',
                    '-quiet'], check=True)
    mask = np.asarray(nib.load(temp).dataobj) > 0
    stats = dict(count=len(tracks), median_mm=float(np.median(lengths)), voxels=int(mask.sum()),
                 sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return tracks, stats, mask


def plot(folder, title, image, tracks):
    zoom = np.linalg.norm(image.affine[:3, :3], axis=0)
    inv = np.linalg.inv(image.affine)
    v = np.asarray(image.dataobj)
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 5), facecolor='#101a27')
    views = [(0, 2), (1, 2), (0, 1)]
    for lines, color in zip(tracks, COLORS):
        selected = np.linspace(0, len(lines) - 1, min(len(lines), 350)).astype(int)
        points = [nib.affines.apply_affine(inv, lines[k]) * zoom for k in selected]
        for ax, dims in zip(axes, views):
            ax.add_collection(LineCollection([q[:, dims] for q in points], colors=[color],
                                             linewidths=.6, alpha=.28, zorder=2))
    for panel, (x, y), label in zip(axes, views, ['Coronal    L → R', 'Sagittal    P → A', 'Axial    L → R']):
        projection = np.percentile(v, 90, axis=3-x-y)
        extent = [-zoom[x]/2, (v.shape[x]-.5)*zoom[x], -zoom[y]/2, (v.shape[y]-.5)*zoom[y]]
        panel.imshow(projection.T, cmap='gray', origin='lower', extent=extent, vmin=0,
                     vmax=np.percentile(projection, 99.8)*1.6, interpolation='bilinear')
        panel.set_title(label, color='#c1d5e8', size=11)
        panel.axis('off')
        panel.set_ylim((0, zoom[y]*v.shape[y]) if y == 2 else (12, 238))
        panel.set_xlim((34, 222) if x == 0 else (12, 238))
    fig.suptitle(f'{title}   /   Corticospinal tracts in native diffusion space',
                 color='white', size=15, y=.96)
    fig.legend([Line2D([], [], color=c, lw=2) for c in COLORS],
               [f'{s.capitalize()} CST   {len(t):,}' for s, t in zip(SIDES, tracks)],
               ncol=2, loc='lower center', frameon=False, labelcolor='white')
    fig.subplots_adjust(left=.018, right=.982, bottom=.12, top=.82, wspace=.032)
    fig.savefig(folder / (title.lower() + '.png'), dpi=135)
    plt.close(fig)


def compare(kul, tractseg, out):
    ref = reference(kul)
    if ref.read_bytes() != reference(tractseg).read_bytes():
        raise ValueError("Both runs must share an identical native diffusion reference")
    out.mkdir(parents=True, exist_ok=True)
    result = {'b0_sha256': hashlib.sha256(ref.read_bytes()).hexdigest()}
    masks = {}
    with tempfile.TemporaryDirectory() as tmp:
        for title, exam in [('KUL', kul), ('TractSeg', tractseg)]:
            method = title.lower()
            status = json.loads((exam / method / 'status.json').read_text())
            if status.get('state') != 'complete' or status.get('space') != 'native_dwi':
                raise ValueError(f'{title} native reconstruction is not complete')
            manifest = exam / method / 'native.complete.json'
            if manifest.exists():
                outputs = json.loads(manifest.read_text())['outputs']
            else:
                # The isolated KUL run stored hashes in the exam record.
                outputs = json.loads((exam / 'status.json').read_text())['results']
            result[method] = {}
            lines = []
            for side in SIDES:
                path = exam / method / 'native' / f'CST_{side}.tck'
                data, stats, mask = metrics(path, ref, Path(tmp) / f'{method}_{side}.nii')
                if stats['count'] != status['streamlines'][f'CST_{side}']:
                    raise ValueError(f'Count changed in {path}')
                key = f'native/{path.name}' if manifest.exists() else path.stem
                if stats['sha256'] != outputs[key]['sha256']:
                    raise ValueError(f'File changed since reconstruction: {path}')
                masks[method, side] = mask
                lines.append(data)
                result[method][side] = stats
            plot(out, title, nib.as_closest_canonical(nib.load(ref)), lines)
    result['voxel_dice'] = {}
    for side in SIDES:
        a, b = masks['kul', side], masks['tractseg', side]
        result['voxel_dice'][side] = float(2*(a & b).sum() / (a.sum()+b.sum()))
    (out / 'comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kul_exam', type=Path)
    parser.add_argument('tractseg_exam', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    compare(args.kul_exam, args.tractseg_exam, args.out)
