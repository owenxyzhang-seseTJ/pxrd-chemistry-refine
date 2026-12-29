#!/usr/bin/env python3
"""Audit explicitly declared complete ligands in ordered P1 CIFs."""
import argparse
import json
import warnings
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np
from ase.io import read as ase_read
from pymatgen.io.cif import CifFile, CifParser


def load_p1(path):
    raw = CifFile.from_file(path)
    if len(raw.data) != 1:
        raise ValueError("Select a single CIF data block before auditing")
    data = next(iter(raw.data.values())).data
    labels = data.get("_atom_site_label", [])
    if not labels or len(set(labels)) != len(labels):
        raise ValueError("Unique atom labels required")
    ops = data.get("_space_group_symop_operation_xyz",
                   data.get("_symmetry_equiv_pos_as_xyz", []))
    if len(ops) != 1 or ops[0].replace(" ", "") != "x,y,z":
        raise ValueError("Expand and validate identity-only P1 first")
    occupancies = data.get("_atom_site_occupancy", [])
    if len(occupancies) != len(labels) or any(
        abs(float(str(v).split("(")[0]) - 1.0) > 1e-6 for v in occupancies
    ):
        raise ValueError("Explicit full occupancy required; review disorder separately")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        structure = CifParser(str(path), frac_tolerance=0).parse_structures(primitive=False)[0]
        atoms = ase_read(str(path))
    by_label = {site.label: i for i, site in enumerate(structure)}
    if set(by_label) != set(labels) or len(structure) != len(labels):
        raise ValueError("Parsing changed atom identity/count")
    ase_counts = Counter(atoms.get_chemical_symbols())
    pmg_counts = Counter(site.specie.symbol for site in structure)
    if ase_counts != pmg_counts or not np.allclose(atoms.cell.array, structure.lattice.matrix, atol=1e-5):
        raise ValueError("ASE and Pymatgen disagree on composition or cell")
    return structure, by_label, {
        "dual_parser_passed": True, "atom_count": len(structure),
        "formula": structure.composition.formula,
        "warnings": [str(w.message) for w in caught],
    }


def displacement(structure, i, j):
    distance, image = structure.lattice.get_distance_and_image(
        structure[i].frac_coords, structure[j].frac_coords
    )
    image = np.asarray(image, dtype=int)
    vector = (structure[j].frac_coords + image - structure[i].frac_coords) @ structure.lattice.matrix
    return float(distance), image, vector


def unwrap(structure, labels, graph, nodes):
    root = min(nodes)
    images = {root: np.zeros(3, dtype=int)}
    subgraph = graph.subgraph(nodes)
    for i, j in nx.bfs_edges(subgraph, root):
        _, image, _ = displacement(structure, labels[i], labels[j])
        images[j] = images[i] + image
    if set(images) != set(nodes):
        raise ValueError(f"Incomplete/disconnected ligand rooted at {root}")
    for i, j in subgraph.edges:
        _, image, _ = displacement(structure, labels[i], labels[j])
        if not np.array_equal(images[j] - images[i], image):
            raise ValueError("Organic component has lattice winding or ambiguous shortest-image bonds")
    cart = {name: (structure[labels[name]].frac_coords + images[name]) @ structure.lattice.matrix
            for name in nodes}
    return images, cart


def kabsch_rms(first, second):
    a = np.asarray(first) - np.mean(first, axis=0)
    b = np.asarray(second) - np.mean(second, axis=0)
    left, _, right = np.linalg.svd(a.T @ b)
    fix = np.eye(3)
    fix[-1, -1] = np.sign(np.linalg.det(left @ right))
    residual = a @ left @ fix @ right - b
    return float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))


def audit(path, spec, reference=None):
    structure, labels, parsing = load_p1(path)
    metals = spec["metals"]
    if len(set(metals)) != len(metals) or not set(metals) <= set(labels):
        raise ValueError("Invalid metal identities")
    assigned = [a for ligand in spec["ligands"] for a in ligand["atoms"]]
    ligand_ids = [ligand["id"] for ligand in spec["ligands"]]
    if len(set(ligand_ids)) != len(ligand_ids):
        raise ValueError("Unique complete-ligand IDs required")
    if len(assigned) != len(set(assigned)) or set(assigned) != set(labels) - set(metals):
        raise ValueError("Assign every nonmetal atom to exactly one complete ligand")
    graph = nx.Graph()
    graph.add_nodes_from(assigned)
    bonds = []
    for row in spec["bonds"]:
        a, b = row["atoms"]
        if a == b or a not in graph or b not in graph or graph.has_edge(a, b):
            raise ValueError("Invalid/duplicate organic bond")
        lo, hi = row["range"]
        if not 0 < lo <= hi:
            raise ValueError("Invalid bond range")
        d, image, _ = displacement(structure, labels[a], labels[b])
        graph.add_edge(a, b)
        bonds.append({"atoms": [a, b], "distance": d, "image": image.tolist(),
                      "range": [lo, hi], "passed": lo <= d <= hi})
    ligand_rows, ligand_of, images_of, carts = [], {}, {}, {}
    for name in assigned:
        if structure[labels[name]].specie.symbol == "H" and graph.degree(name) != 1:
            raise ValueError(f"Hydrogen {name} must have exactly one declared host")
    for ligand in spec["ligands"]:
        nodes = ligand["atoms"]
        if not nodes or not nx.is_connected(graph.subgraph(nodes)):
            raise ValueError("Each complete ligand must be connected")
        members = set(nodes)
        if any(v not in members for u in nodes for v in graph.neighbors(u)):
            raise ValueError("An organic bond crosses declared ligand identities")
        images, cart = unwrap(structure, labels, graph, nodes)
        counts = Counter(structure[labels[n]].specie.symbol for n in nodes)
        ligand_rows.append({"id": ligand["id"], "type": ligand["type"], "formula_counts": dict(counts),
                            "root": min(nodes), "atom_count": len(nodes)})
        ligand_of.update(dict.fromkeys(nodes, ligand))
        images_of.update(images)
        carts.update(cart)
    coordination, unexpected = [], []
    declarations = {row["metal"]: row for row in spec["coordination"]}
    if len(declarations) != len(spec["coordination"]) or set(declarations) != set(metals):
        raise ValueError("Declare coordination for every metal exactly once")
    candidates = [n for n in assigned if structure[labels[n]].specie.symbol in {"N", "O"}]
    for metal, row in declarations.items():
        donors = row["donors"]
        if len(donors) != len(set(donors)) or not set(donors) <= set(assigned):
            raise ValueError("Invalid donor list")
        donor_rows, vectors, molecule_keys = [], [], set()
        lo, hi = row["range"]
        if not 0 < lo <= hi:
            raise ValueError("Invalid coordination distance range")
        for donor in donors:
            d, image, vector = displacement(structure, labels[metal], labels[donor])
            if d <= 1e-8:
                raise ValueError("Coincident metal and donor")
            whole_image = image - images_of[donor]
            ligand = ligand_of[donor]
            molecule_keys.add((ligand["id"], tuple(whole_image)))
            vectors.append(vector)
            donor_rows.append({"atom": donor, "element": structure[labels[donor]].specie.symbol,
                               "distance": d, "image": image.tolist(), "ligand_id": ligand["id"],
                               "ligand_type": ligand["type"], "ligand_image": whole_image.tolist(),
                               "passed": lo <= d <= hi})
        norms = [np.linalg.norm(v) for v in vectors]
        angles = []
        for i in range(len(vectors)):
            for j in range(i + 1, len(vectors)):
                cosine = np.dot(vectors[i], vectors[j]) / (norms[i] * norms[j])
                angles.append(float(np.degrees(np.arccos(np.clip(cosine, -1, 1)))))
        coordination.append({"metal": metal, "coordination_number": len(donors),
                             "donors": donor_rows, "angles_degree": angles,
                             "ligand_type_count": len({r["ligand_type"] for r in donor_rows}),
                             "whole_ligand_image_count": len(molecule_keys)})
        for name in candidates:
            if name in donors:
                continue
            d, image, _ = displacement(structure, labels[metal], labels[name])
            if d <= spec.get("secondary_cutoff", 3.5):
                unexpected.append({"metal": metal, "atom": name, "distance": d, "image": image.tolist(),
                                   "interpretation": "unassigned contact; evaluate chemistry manually"})
    rigid = []
    if reference:
        ref, ref_labels, _ = load_p1(reference)
        mapping = spec.get("reference_labels", {n: n for n in labels})
        if set(mapping) != set(labels) or len(set(mapping.values())) != len(mapping):
            raise ValueError("Reference mapping must be bijective over all candidate atoms")
        for name in labels:
            if mapping[name] not in ref_labels or structure[labels[name]].specie != ref[ref_labels[mapping[name]]].specie:
                raise ValueError("Reference element/label mismatch")
        mapped_indices = {n: ref_labels[mapping[n]] for n in assigned}
        ref_carts = {}
        for ligand in spec["ligands"]:
            _, cart = unwrap(ref, mapped_indices, graph, ligand["atoms"])
            ref_carts.update(cart)
        for fragment in spec.get("rigid_fragments", []):
            nodes = fragment["atoms"]
            if len(nodes) < 3 or len(set(nodes)) != len(nodes) or not set(nodes) <= set(assigned):
                raise ValueError("Rigid fragment requires at least three distinct organic atoms")
            rms = kabsch_rms([ref_carts[n] for n in nodes], [carts[n] for n in nodes])
            rigid.append({"id": fragment["id"], "rms": rms, "limit": fragment["max_rms"],
                          "passed": rms <= fragment["max_rms"]})
    all_coords = structure.distance_matrix.copy()
    np.fill_diagonal(all_coords, np.inf)
    declared_passed = all(r["passed"] for r in bonds) and all(
        d["passed"] for r in coordination for d in r["donors"]
    ) and all(r["passed"] for r in rigid)
    rigid_complete = not spec.get("rigid_fragments") or reference is not None
    return {"parsing": parsing, "ligands": ligand_rows, "bonds": bonds,
            "coordination": coordination, "unassigned_no_contacts": unexpected,
            "rigid_fragments": rigid, "rigid_validation_complete": rigid_complete,
            "minimum_pair_distance": float(np.min(all_coords)),
            "declared_geometry_passed": declared_passed,
            "manual_review_required": True,
            "interpretation": "Declared-graph geometry audit; charge, bond order, unseen bonds and nonbonded contacts need chemistry review"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("--spec", required=True, type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    report = audit(args.cif, json.loads(args.spec.read_text()), args.reference)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "declared_geometry_passed": report["declared_geometry_passed"]}))


if __name__ == "__main__":
    main()
