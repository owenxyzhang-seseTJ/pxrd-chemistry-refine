# Portable input contracts

## Structure audit

Input must be an explicitly identity-only P1 CIF with unique raw labels and full occupancies. Partial occupancy/disorder requires a separate reviewed model; the script will not silently order it. Label mapping to a reference is explicit when labels differ. No automatic solvent deletion or bond guessing is performed.

```json
{
  "metals": ["Zn1"],
  "ligands": [
    {"id": "L1", "type": "pyridyl", "atoms": ["C1", "N1", "H1"]}
  ],
  "bonds": [
    {"atoms": ["C1", "N1"], "range": [1.2, 1.6]},
    {"atoms": ["C1", "H1"], "range": [0.9, 1.1]}
  ],
  "coordination": [
    {"metal": "Zn1", "donors": ["N1"], "range": [1.8, 2.4]}
  ],
  "secondary_cutoff": 3.5,
  "reference_labels": {"C1": "C1", "N1": "N1", "H1": "H1", "Zn1": "Zn1"},
  "rigid_fragments": [
    {"id": "ring", "atoms": ["C1", "N1", "H1"], "max_rms": 0.05}
  ]
}
```

This schematic fragment is deliberately incomplete chemistry: replace it with **every atom and intended bond** in the actual full ligands. All nonmetal atoms must be assigned to exactly one ligand. Every ligand must be finite and connected under the declared periodic bonds. Lattice-winding organic components require an explicit extended-organic-framework representation outside this script.

For `--reference`, ligand coordinates are unwrapped using the declared bond graph; a reference CIF may have different labels through `reference_labels`. Atom elements and occupancies must match. Kabsch RMS removes translations/rotations and detects internal strain. Without a reference, rigid-fragment validation is reported as unrun. Coordination declarations must cover all metal sites. All unassigned N/O contacts within `secondary_cutoff` are listed for manual evaluation. Ranges are **task-specific**, not defaults for all metals.

Bond image `[i,j,k]` means the donor or endpoint lies at its stored fractional coordinates plus that translation, relative to the start atom. Ligand image identifies the translation of a whole unwrapped ligand root. Different ligand images count separately even if labels are the same.

## Profile metrics

CSV header: `two_theta_deg,y_observed,y_calculated,y_background,weight`. Extra columns are allowed. Strictly increasing finite angle values, finite nonnegative weights, at least one positive weight, and a positive weighted observed squared norm are required. Background may be omitted (zero); weight may be omitted (constant one, explicitly reported).

Rwp uses unclipped observed/calculated values. Correlation uses background-subtracted intensities. Strong peak finding uses clipped net signals and prominence/height relative to the observed maximum. Report missing calculated peaks as unmatched, never a perfect empty match. Regional windows are selected explicitly through `--bands 5,12,20,30,45`. No smoothing or axis correction is applied.

## GSAS-II manifest

```json
{
  "profile_policy_id": "common-policy-v1",
  "range": [5, 45],
  "background_terms": 8,
  "po_order": 6,
  "refine_cell_zero": false,
  "models": [
    {"candidate_id": "H0", "pattern": "vacuum.xye", "instrument": "equivalent.instprm", "cif": "H0.cif"}
  ]
}
```

Paths are relative to the manifest. Fit output directories must be new. Set `refine_cell_zero` for all candidates together when comparing that freedom. Supply physically justified instrument/asymmetry parameters in the instrument file. The portable script uses fixed atomic coordinates, shared background/U/V/W/PO policy and sequential zero/cell refinement. It does not certify positive widths, reasonable PO or chemical validity; inspect these and run structure/profile audits on outputs.
