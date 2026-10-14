#!/usr/bin/env python3
"""Uniform fixed-coordinate GSAS-II fits with optional cell/zero refinement."""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np


def snapshot(project, hist, phase, folder, name):
    project.save(str(folder / f"{name}.gpx"))
    phase.export_CIF(str(folder / f"{name}.cif"), quickmode=True)
    x, observed, weights, calculated, background, difference = map(np.asarray, hist.data["data"][1])
    lo, hi = hist.data["Limits"][1]
    mask = (x >= lo) & (x <= hi)
    profile = folder / f"{name}.csv"
    np.savetxt(profile, np.column_stack([a[mask] for a in
               (x, observed, calculated, background, difference, weights)]), delimiter=",",
               header="two_theta_deg,y_observed,y_calculated,y_background,y_difference,weight", comments="")
    instrument = {}
    for key, value in hist.data["Instrument Parameters"][0].items():
        if isinstance(value, list) and len(value) > 1 and isinstance(value[1], (float, int, np.number)):
            instrument[key] = float(value[1])
    return {"stage": name, "rwp_percent": float(hist.residuals["wR"]),
            "cell": [float(v) for v in phase.data["General"]["Cell"][1:8]],
            "instrument": instrument, "profile": str(profile.name)}


def run(manifest_path, output, gsas_root=None):
    if gsas_root:
        sys.path.insert(0, str(gsas_root))
    from GSASII import GSASIIscriptable as gsas
    spec = json.loads(manifest_path.read_text())
    root = manifest_path.resolve().parent
    low, high = spec["range"]
    if not 0 <= low < high < 180:
        raise ValueError("Invalid fit range")
    if spec["po_order"] not in (0, 4, 6):
        raise ValueError("Supported comparison orders are 0, 4, 6")
    if not isinstance(spec["background_terms"], int) or not 1 <= spec["background_terms"] <= 36:
        raise ValueError("Invalid background complexity")
    identifiers = [r["candidate_id"] for r in spec["models"]]
    if not identifiers or len(set(identifiers)) != len(identifiers) or any(
        not re.fullmatch(r"[A-Za-z0-9_-]+", name) for name in identifiers
    ):
        raise ValueError("Unique safe candidate IDs required")
    for row in spec["models"]:
        for key in ("pattern", "instrument", "cif"):
            if not (root / row[key]).is_file():
                raise FileNotFoundError(row[key])
    output.mkdir(parents=True, exist_ok=False)
    results = []
    for row in spec["models"]:
        folder = output / row["candidate_id"]
        folder.mkdir()
        project = gsas.G2Project(newgpx=str(folder / "working.gpx"))
        hist = project.add_powder_histogram(str(root / row["pattern"]), str(root / row["instrument"]),
                                            fmthint="Topas xye")
        phase = project.add_phase(str(root / row["cif"]), phasename=row["candidate_id"],
                                  histograms=[hist], fmthint="CIF")
        # Add-phase defaults do not refine coordinates. Keep all atom flags empty explicitly.
        pointer = phase.data["General"]["AtomPtrs"][0]
        for atom in phase.data["Atoms"]:
            atom[pointer - 1] = ""
        hist.set_refinements({"Limits": [low, high]})
        def refine(cycles):
            project.set_Controls("cycles", cycles)
            project.refine(printFile=str(folder / "refinement.lst"), makeBack=True)
        refine(0)
        hist.set_refinements({"Background": {"type": "chebyschev", "no. coeffs": spec["background_terms"], "refine": True}})
        refine(6)
        hist.set_refinements({"Instrument Parameters": ["U", "V", "W"]})
        refine(6)
        if spec["po_order"]:
            phase.HAPvalue("PO", spec["po_order"], [hist])
            phase.set_HAP_refinements({"Pref.Ori.": True}, [hist])
            refine(10)
        stages = [snapshot(project, hist, phase, folder, "profile")]
        if spec.get("refine_cell_zero", False):
            hist.clear_refinements({"Background": True})
            hist.clear_refinements({"Instrument Parameters": ["U", "V", "W"]})
            if spec["po_order"]:
                phase.clear_HAP_refinements({"Pref.Ori.": True}, [hist])
            hist.set_refinements({"Instrument Parameters": ["Zero"]})
            refine(8)
            stages.append(snapshot(project, hist, phase, folder, "zero"))
            phase.set_refinements({"Cell": True})
            refine(10)
            stages.append(snapshot(project, hist, phase, folder, "cell_zero"))
        results.append({"candidate_id": row["candidate_id"], "stages": stages})
        (output / "fits.json").write_text(json.dumps({
            "profile_policy_id": spec["profile_policy_id"], "policy": spec,
            "atomic_coordinates_fixed": True, "results": results,
            "review_required": "Check widths, PO coefficients, convergence, CIF chemistry and residuals",
        }, indent=2) + "\n")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--gsas-root", type=Path)
    args = parser.parse_args()
    run(args.manifest, args.output_dir, args.gsas_root)
    print(args.output_dir / "fits.json")


if __name__ == "__main__":
    main()
