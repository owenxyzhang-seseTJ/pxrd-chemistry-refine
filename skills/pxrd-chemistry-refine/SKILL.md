---
name: pxrd-chemistry-refine
description: Compare, audit and refine powder-XRD structure candidates for flexible MOFs and coordination frameworks, including vacuum-activated and gas-loaded phases, with complete periodic ligands and explicit chemistry constraints.
---

# PXRD Chemistry Refine

Deliver a reproducible candidate comparison, chemically constrained refinement, versioned CIFs and an evidence-bounded conclusion. Determine whether the request concerns candidate audit, model comparison, or re-solving/refinement. Read [input-contract.md](references/input-contract.md) for script inputs and [workflow.md](references/workflow.md) for refinement decisions. Read [lessons.md](references/lessons.md) when selecting constraints or interpreting failed optimization.

## Establish the model and coordinate system

Inspect raw CIF loops, disorder, occupancy, atom identity and symmetry before expanding. If available, use `clean-cif` for representation repair; otherwise follow the same source-preserving, whole-fragment expansion and dual-parser checks. P1 expansion alone does not establish chemical validity. Keep original inputs intact.

Record the measured and equivalent wavelengths separately. An axis already transformed by Bragg's law must not be transformed again. 1.54056 Å corresponds to Cu Kα1, not Mo Kα. Record profile units, normalization, fit range and uncertainty treatment. Missing count uncertainties make Rwp a comparative metric, not a formal statistical goodness-of-fit.

## Audit complete periodic ligands

Use explicit atom identities and lattice image vectors. Do not inherit numerical atom indices from another CIF or assume parsers preserve ordering. Verify every ligand's formula, internal bonds, protonation and chemical connectivity. Preserve rigid bridge/ring fragments; allow declared cage–carboxylate and central pyridyl torsions without stretching their joining bonds.

Report ligand **types**, complete ligand **molecules/images**, and donor **atoms** separately. A ZnN2O2 center may receive donors from four distinct molecules belonging to two ligand types. A unit-cell quotient graph does not prove all ligands bridge the same physical pair of metals. Determine metal images from periodic edges before assigning dimers or framework dimensionality.

Check all nearby N/O donors independently of the assumed topology. List primary coordination and longer secondary contacts separately; a long Zn···OH distance alone does not prove a fifth coordination bond. Inspect donor approach, coordination angles, valence/proton bookkeeping, nonbonded contacts and complete carboxylates. Bond-valence parameters must match ion/donor chemistry and cannot replace the other checks.

`scripts/audit_structure.py` accepts declared P1 ligands/bonds and reports dual parsing, periodic bond images, metal-to-whole-ligand assignments, distances and rigid-fragment RMS. Read its spec contract before use. Unknown or unvalidated declarations remain hypotheses.

## Compare and refine

Obtain single-phase Le Bail baselines; test residual synthesized-phase admixture where justified. Use the same background, peak shape, asymmetry, size/strain parameterization, PO complexity, fit window, weights and structural freedom across chemical candidates. Choose the lowest sufficient PO order (a task-specific tolerance, e.g. 0.5 percentage points). Verify the resulting width function remains physical and inspect PO coefficients/negative intensity artifacts.

Rank chemically admissible candidates before choosing by profile residual. Preserve rejected candidates and explicit rejection reasons. Never soften a chemical gate after seeing that a favored candidate fails. Geometry inherited from a flawed reference also needs an absolute plausibility check.

Optimize complete fragments with declared topology. Prefer exact rigid fragments and torsion coordinates; if independent rigid bodies are connected by restraints, check their joint bonds after every optimization. Robust losses can suppress the penalty on an impossible stretched bond. Use strict chemical terms or exact constraints and a post-fit gate. Report nonconvergence and bounded parameters. If coordinate refinement fails, fixed-coordinate cell/zero refinement is a legitimate limited result.

`scripts/gsas_fit.py` performs uniform GSAS-II background/U/V/W/PO fits and optional fixed-coordinate cell/zero refinement. Locate the user's existing GSAS-II installation; use `--gsas-root` only when required. It does not implement Le Bail solving, mixed-phase inference or torsion search. Build these task-specific stages using the recorded model and installed backend.

Use `scripts/profile_metrics.py` to evaluate weighted Rwp, net intensity correlation, regional residuals and strong-peak mismatches. Nearest-peak errors are screening diagnostics, not indexed reflection assignments; inspect overlaps and unmatched peaks explicitly.

## Chemical hypotheses and loaded phases

Keep unchanged topology as H0. Enumerate hydroxyl coordination/substitution, proton-coupled donor switching or dehydration only when relevant functional groups exist. For each candidate record atom/proton/water loss, formal charge, bond edits, donor set and degrees of freedom. Reject graphs whose chemistry cannot close. FTIR carbonyl shifts can rank hypotheses but do not prove esterification without independent evidence.

Use multiple vacuum temperatures to check a common topology before propagating it to gas-loaded phases. Permit phase-specific cells and conformations. Convert uptake using the chosen STP molar volume and the actual dry-host formula mass: molecules per formula = uptake(cm3/g) × mass(g/mol) / molar volume(cm3/mol). Recalculate for dehydrated compositions; fixed occupancies must match total loading and cell Z. Light, partly occupied guests usually have nonunique PXRD positions.

## Deliver and qualify

Deliver candidate ledger, chemical audits, equal-freedom fit metrics, difference profiles, versioned CIFs and reproducible commands. Verify final CIFs by Pymatgen/ASE, roundtrip, composition/occupancy, complete ligand graph, metal coordination, contacts and PXRD back-calculation. Mark unrun stages as unrun.

Use task-agreed solution gates (illustrative: structure–Le Bail Rwp gap ≤5 pp, correlation ≥0.95, strong-peak errors ≤0.05° plus no unexplained strong/systematic residuals). These are practical screening targets, not universal proof of uniqueness. A failing result remains a ranked/refined candidate. Even a passing result requires competing-cell/topology and parameter-identifiability assessment before calling it unique.
