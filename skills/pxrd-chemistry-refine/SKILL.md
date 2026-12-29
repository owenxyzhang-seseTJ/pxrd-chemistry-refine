---
name: pxrd-chemistry-refine
description: Compare, audit and refine powder-XRD structure candidates for flexible MOFs and coordination frameworks, including vacuum-activated and gas-loaded phases, with complete periodic ligands and explicit chemistry constraints.
---

# Chemically constrained powder refinement

Choose the work that answers the question. A coordination audit can end with a periodic graph. A comparison needs competing models with equal fitting freedom. For a full refinement choose the search and backend from the data, revise hypotheses when residuals or chemistry disagree, and retain rejected candidates with reasons.

## Periodic identity

Inspect the original CIF loops, symmetry, occupancy, disorder and labels. Preserve source files, complete fragments, structural water, counterions and proton balance. Expand whole molecules and check independent ASE and Pymatgen reads. For explicit, fully occupied P1 models use `scripts/audit_structure.py` with the [input contract](references/input-contract.md). Match atoms by identity across files.

Report donor atoms, ligand types and whole ligand images separately. A ZnN₂O₂ site may receive four molecules of two types. Trace lattice translations through each bridge to identify physical metal pairs and periodic connectivity. Inspect all nearby N/O sites, approach angles, carboxylates, valence, protonation, nonbonded contacts and secondary interactions. Assess bond valence with parameters appropriate to the donor and ion.

## Diffraction and refinement

Record measured and equivalent wavelengths, axis transformations, normalization, weights and fit window. Apply Bragg conversion once. Cu Kα₁ is 1.54056 Å. Use comparative Rwp when count uncertainties are unavailable.

Use [refinement decisions](references/workflow.md) for Le Bail baselines, phase mixtures, preferred orientation and shared profile freedom. Choose the simplest physical width and orientation model that fits the data. Set chemical criteria before ranking. Keep bridges and rings rigid where warranted, allow declared torsions, and inspect individual joining bonds after every optimization. Use the [failure cases](references/lessons.md) to diagnose strain or ambiguous coordination.

- `scripts/gsas_fit.py` fits shared GSAS-II background, U/V/W and preferred orientation with optional fixed-coordinate cell/zero refinement. Use `--gsas-root` when necessary.
- `scripts/profile_metrics.py` reports weighted Rwp, net correlation, regional residuals and nearest peak differences. Inspect overlaps, missing peaks and systematic residuals against indexed reflections.

For activation or loading, test unchanged topology alongside chemically possible alternatives. Track water loss, charge, proton transfers and donor changes. Compare vacuum temperatures and permit phase-specific cells and torsions. Convert uptake to molecules per formula unit using uptake in cm³/g × dry formula mass in g/mol ÷ STP molar volume in cm³/mol. Multiply by Z for cell totals and account for multiplicity.

Deliver the requested audits, comparison or versioned CIFs with reproducible commands. Recheck exported composition, occupancies, periodic graph, contacts and back-calculated profile. Interpret fit gaps against Le Bail, competing cells, topology and parameter identifiability.
