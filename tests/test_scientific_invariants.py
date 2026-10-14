"""Synthetic tests for failures observed in complete-ligand PXRD workflows."""
import copy
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

SCRIPTS = Path(__file__).resolve().parents[1] / "skills/pxrd-chemistry-refine/scripts"
sys.path.insert(0, str(SCRIPTS))
from audit_structure import audit, displacement, kabsch_rms
from profile_metrics import evaluate


class StructureChecks(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="pxrd-synthetic-")
        self.root = Path(self.temporary.name)
        # A finite ligand crosses x=0, with two ends binding different images of Zn1.
        self.structure = Structure(Lattice.cubic(10), ["Zn", "N", "C", "C", "N"],
                                   [[.5,.5,.5],[.72,.5,.5],[.87,.5,.5],[.02,.5,.5],[.17,.5,.5]],
                                   labels=["Zn1","N1","C1","C2","N2"])
        self.path = self.root / "candidate.cif"
        self.write(self.structure, self.path)
        self.spec = {
            "metals": ["Zn1"],
            "ligands": [{"id":"L1","type":"N-linker","atoms":["N1","C1","C2","N2"]}],
            "bonds": [{"atoms":p,"range":[1.4,1.6]} for p in
                      [["N1","C1"],["C1","C2"],["C2","N2"]]],
            "coordination": [{"metal":"Zn1","donors":["N1","N2"],"range":[2.0,3.5]}],
            "rigid_fragments": [{"id":"fragment","atoms":["N1","C1","C2","N2"],"max_rms":.05}],
        }

    def tearDown(self):
        self.temporary.cleanup()

    def write(self, structure, path):
        CifWriter(structure, symprec=None).write_file(path)

    def test_periodic_ligand_images_and_rigid_reference(self):
        result = audit(self.path, self.spec, self.path)
        self.assertTrue(result["declared_geometry_passed"])
        self.assertEqual(result["coordination"][0]["ligand_type_count"], 1)
        self.assertEqual(result["coordination"][0]["whole_ligand_image_count"], 2)
        self.assertTrue(any(r["image"] != [0,0,0] for r in result["bonds"]))

    def test_stretched_joint_is_rejected_despite_connected_graph(self):
        stretched = self.structure.copy()
        stretched.translate_sites([3,4], [.04,0,0], frac_coords=True)
        path = self.root / "stretched.cif"
        self.write(stretched, path)
        result = audit(path, self.spec, self.path)
        self.assertFalse(result["declared_geometry_passed"])
        self.assertTrue(any(not r["passed"] for r in result["bonds"]))

    def test_incomplete_ligand_declaration_rejected(self):
        spec = copy.deepcopy(self.spec)
        spec["ligands"][0]["atoms"].remove("N2")
        with self.assertRaises(ValueError):
            audit(self.path, spec)

    def test_skew_cell_image_uses_true_lattice_minimum(self):
        lattice = Lattice([[10,0,0],[9,2,0],[0,0,10]])
        s = Structure(lattice,["C","C"],[[0,0,0],[.49,.49,0]])
        distance, image, _ = displacement(s,0,1)
        naive = np.linalg.norm(np.array([.49,.49,0]) @ lattice.matrix)
        self.assertLess(distance, naive)
        self.assertNotEqual(image.tolist(),[0,0,0])

    def test_rigid_rotation_does_not_count_as_strain(self):
        a = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])
        r = np.array([[0,-1,0],[1,0,0],[0,0,1]])
        self.assertLess(kabsch_rms(a, a @ r + 5),1e-10)
        b = a.astype(float); b[0] += .5
        self.assertGreater(kabsch_rms(a,b),.05)


class ProfileChecks(unittest.TestCase):
    def data(self):
        x = np.linspace(5,15,1001)
        y = np.exp(-((x-10)/.1)**2)+.1
        return {"two_theta_deg":x,"y_observed":y,"y_calculated":y.copy(),"y_background":np.full_like(x,.1)}

    def test_perfect_fit_and_constant_weight(self):
        result = evaluate(self.data(),[5,10,15])
        self.assertAlmostEqual(result["rwp_percent"],0)
        self.assertAlmostEqual(result["net_correlation"],1)
        self.assertEqual(result["strong_peaks_matched"],1)

    def test_missing_calculated_peak_is_unmatched(self):
        data = self.data(); data["y_calculated"] = data["y_background"].copy()
        result = evaluate(data)
        self.assertEqual(result["strong_peaks_matched"],0)
        self.assertEqual(result["strong_peak_errors"],[None])
        self.assertIsNone(result["net_correlation"])

    def test_negative_weight_or_repeated_axis_rejected(self):
        data = self.data(); data["weight"] = -np.ones_like(data["two_theta_deg"])
        with self.assertRaises(ValueError): evaluate(data)
        data = self.data(); data["two_theta_deg"][1] = data["two_theta_deg"][0]
        with self.assertRaises(ValueError): evaluate(data)


if __name__ == "__main__":
    unittest.main()
