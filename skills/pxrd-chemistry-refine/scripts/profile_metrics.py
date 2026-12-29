#!/usr/bin/env python3
"""Evaluate a fitted PXRD CSV without changing the measured axis/data."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks


def rwp(observed, calculated, weights):
    norm = np.sum(weights * observed**2)
    if norm <= 0:
        raise ValueError("Weighted observed squared norm must be positive")
    return float(100 * np.sqrt(np.sum(weights * (observed - calculated)**2) / norm))


def evaluate(data, bands=None, tolerance=0.05):
    required = {"two_theta_deg", "y_observed", "y_calculated"}
    if not required <= set(data):
        raise ValueError("Missing required profile columns")
    x, observed, calculated = [np.asarray(data[k], dtype=float) for k in
                              ("two_theta_deg", "y_observed", "y_calculated")]
    background = np.asarray(data["y_background"], dtype=float) if "y_background" in data else np.zeros_like(x)
    weights = np.asarray(data["weight"], dtype=float) if "weight" in data else np.ones_like(x)
    arrays = [x, observed, calculated, background, weights]
    if x.ndim != 1 or len(x) < 3 or any(a.shape != x.shape or not np.all(np.isfinite(a)) for a in arrays):
        raise ValueError("Profile columns must be equally sized finite 1D arrays")
    if np.any(np.diff(x) <= 0) or np.any(weights < 0) or not np.any(weights > 0):
        raise ValueError("Increasing angles and nonnegative, nonzero weights required")
    net_obs, net_calc = observed - background, calculated - background
    corr = float(np.corrcoef(net_obs, net_calc)[0, 1]) if np.std(net_obs) > 0 and np.std(net_calc) > 0 else None
    clipped_obs, clipped_calc = np.maximum(net_obs, 0), np.maximum(net_calc, 0)
    op, _ = find_peaks(clipped_obs, prominence=0.02 * max(clipped_obs.max(), 1e-12))
    cp, _ = find_peaks(clipped_calc, prominence=0.02 * max(clipped_calc.max(), 1e-12))
    strong = x[op[clipped_obs[op] >= 0.1 * clipped_obs.max()]]
    if len(cp):
        # Peaks are ordered. Only the two neighbours can be closest.
        peaks = x[cp]
        right = peaks.searchsorted(strong)
        left = peaks[np.maximum(right - 1, 0)]
        right = peaks[np.minimum(right, len(peaks) - 1)]
        errors = np.minimum(np.abs(strong - left), np.abs(right - strong)).tolist()
    else:
        errors = [None] * len(strong)
    rows = []
    if bands:
        if len(bands) < 2 or any(b <= a for a, b in zip(bands, bands[1:])):
            raise ValueError("Band edges must be increasing")
        for n, (lo, hi) in enumerate(zip(bands, bands[1:])):
            end = "right" if n == len(bands) - 2 else "left"
            window = slice(x.searchsorted(lo), x.searchsorted(hi, side=end))
            obs, w = observed[window], weights[window]
            rows.append({"range": [lo, hi], "points": len(obs),
                         "rwp_percent": rwp(obs, calculated[window], w) if np.sum(w * obs**2) > 0 else None})
    return {"rwp_percent": rwp(observed, calculated, weights), "net_correlation": corr,
            "weighting": "supplied" if "weight" in data else "constant one; comparative only",
            "strong_peak_count": len(strong),
            "strong_peak_positions": strong.tolist(),
            "strong_peak_errors": errors,
            "strong_peaks_matched": sum(e is not None and e <= tolerance for e in errors),
            "unmatched_calculated_peaks_absent": sum(e is None for e in errors),
            "peak_tolerance_degree": tolerance, "bands": rows,
            "peak_match_method": "nearest detected maximum; not unique reflection indexing"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--bands", help="Comma-separated increasing angular boundaries")
    args = parser.parse_args()
    values = np.genfromtxt(args.csv, delimiter=",", names=True)
    data = {name: np.atleast_1d(values[name]) for name in values.dtype.names}
    report = evaluate(data, [float(v) for v in args.bands.split(",")] if args.bands else None)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "rwp_percent": report["rwp_percent"]}))


if __name__ == "__main__":
    main()
