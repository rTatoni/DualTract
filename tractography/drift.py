# SPDX-License-Identifier: MPL-2.0
"""Historical quadratic signal drift correction in acquisition order."""
import json
import shutil

import nibabel as nib
import numpy as np

from .inputs import load_image, same_grid


def brain_mask(path, reference):
    image = load_image(path, (3,))
    same_grid(image, reference)
    values = np.asarray(image.dataobj)
    if not np.isin(values, [0, 1]).all() or not values.any():
        raise ValueError("Expected a nonempty binary brain mask")
    return values.astype(bool)


def _means(data, mask, indices):
    means = []
    for index in indices:
        values = data[..., index][mask]
        valid = values[values > 1e-5]
        if not valid.size:
            raise ValueError(f"No positive masked b0 signal at volume {index}")
        means.append(float(valid.mean(dtype=np.float64)))
    return np.asarray(means)


def _correct(source, mask_path, bval, output, report):
    image = load_image(source, (4,))
    mask = brain_mask(mask_path, image)
    count = image.shape[3]
    b = np.loadtxt(bval, ndmin=1)
    if b.shape != (count,) or not np.isfinite(b).all() or (b < 0).any():
        raise ValueError("Expected one finite nonnegative b-value per volume")
    # This is the historical Python drift threshold, independent of the
    # MRtrix b0 selection used for paired correction and registration.
    indices = np.flatnonzero(b < 50)
    report.update(volume_count=count, b0_indices=indices.tolist(), mask_voxels=int(mask.sum()))
    data = image.get_fdata(dtype=np.float32, caching="unchanged")
    if any(not np.isfinite(data[..., i]).all() for i in range(count)):
        raise ValueError("Non-finite diffusion signal before drift correction")
    raw = _means(data, mask, indices)
    report["raw_means"] = raw.tolist()
    if len(indices) < 3:
        if source.name.endswith(".nii.gz") == output.name.endswith(".nii.gz"):
            shutil.copyfile(source, output)
        else:
            nib.save(image, output)
        report.update(outcome="skipped", reason="Fewer than three b0 references")
        return

    coefficients = np.polyfit(indices, raw, 2)
    fitted = np.polyval(coefficients, np.arange(count))
    invalid = np.flatnonzero(~np.isfinite(fitted) | (fitted <= 1e-9))
    if invalid.size:
        report["invalid_fit_indices"] = invalid.tolist()
        raise ValueError(f"Invalid fitted drift signal at volume {invalid[0]}")
    factors = raw[0] / (fitted + 1e-9)
    report.update(coefficients=coefficients.tolist(), fitted=fitted.tolist(),
                  reference=float(raw[0]), residuals=(raw - fitted[indices]).tolist(),
                  factors=factors.tolist())
    # Nibabel loads the file with copy-on-write mapping. Scale one volume
    # at a time to avoid allocating a second full diffusion acquisition.
    with np.errstate(over="raise", invalid="raise"):
        for i, factor in enumerate(factors):
            np.multiply(data[..., i], factor, out=data[..., i])
    report["corrected_means"] = _means(data, mask, indices).tolist()
    result = nib.Nifti1Image(data, image.affine, header=image.header)
    result.set_data_dtype(np.float32)
    nib.save(result, output)
    report["outcome"] = "applied"


def _plot(report, path):
    """Render the fit and residuals without a plotting or display dependency."""
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="760" height="420" '
           'font-family="sans-serif" font-size="13" fill="#20354b">',
           '<rect width="100%" height="100%" fill="white"/>']
    last = report["volume_count"] - 1
    for top, keys, label in (
        (50, ("raw_means", "fitted", "corrected_means"), "Masked b0 signal"),
        (245, ("residuals",), "Residuals (observed minus fitted)"),
    ):
        baseline = report["reference"] if top == 50 else 0
        values = [baseline] + [v for key in keys for v in report[key]]
        low, high = min(values), max(values)
        pad = max((high - low) * 0.2, report["reference"] * 1e-6)
        low, high = low - pad, high + pad

        def xy(i, value):
            return 100 + 630 * i / last, top + 120 * (high - value) / (high - low)

        svg.append(f'<text x="100" y="{top-22}" font-weight="bold">{label}</text>')
        for value in (low, baseline, high):
            _, y = xy(0, value)
            svg.append(f'<path d="M100 {y}h630" stroke="#bccbd6" stroke-dasharray="4 3"/>')
            svg.append(f'<text x="92" y="{y+4}" text-anchor="end">{value:.5g}</text>')
        for key, color, name, x in zip(keys, ("#243e63", "#bb482a", "#008269"),
                                       ("Observed", "Quadratic fit", "Corrected"), (405, 510, 640)):
            if key != "residuals":
                svg.append(f'<text x="{x}" y="{top-22}" fill="{color}">{name}</text>')
            if key == "fitted":
                points = " ".join("%.2f,%.2f" % xy(i, v) for i, v in enumerate(report[key]))
                svg.append(f'<polyline points="{points}" stroke="{color}" fill="none" stroke-width="2"/>')
            else:
                for i, value in zip(report["b0_indices"], report[key]):
                    cx, cy = xy(i, value)
                    radius = 5 if key == "raw_means" else 3
                    svg.append(f'<circle cx="{cx}" cy="{cy}" r="{radius}" fill="{color}"/>')
    svg.extend(['<text x="100" y="395">0</text>', '<text x="365" y="395">Volume index</text>',
                f'<text x="730" y="395" text-anchor="end">{last}</text>', '</svg>'])
    path.write_text("\n".join(svg))


def correct_drift(source, mask_path, bval, output, diagnostics):
    """Write the corrected (or unchanged) DWI and a machine-readable fit record."""
    plot = diagnostics.with_suffix(".svg")
    if any(path.exists() or path.is_symlink() for path in (output, diagnostics, plot)):
        raise FileExistsError("Drift correction requires fresh outputs")
    report = {"model": "quadratic", "b0_threshold": "b < 50", "volume_index_base": 0}
    try:
        _correct(source, mask_path, bval, output, report)
        if report["outcome"] == "applied":
            _plot(report, plot)
            report["plot"] = plot.name
    except Exception as exc:
        report.update(outcome="failed", reason=str(exc))
        raise
    finally:
        diagnostics.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return report
