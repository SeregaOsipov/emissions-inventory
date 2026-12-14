"""Tests for ICON-ART CB05 HERMES configuration, speciation consistency, and WriterIconArt mapping."""
from __future__ import annotations

import ast
import csv
from pathlib import Path
import sys
import unittest

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT / "cli") not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT / "cli"))
_HERMES_PKG_ROOT = _REPO_ROOT / "models" / "hermesv3_gr"
if str(_HERMES_PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(_HERMES_PKG_ROOT))

import generate_icon_emissions as gie  # noqa: E402
from hermesv3_gr.modules.writing.writer_icon_art import _ICON_SPECIES_SPEC  # noqa: E402


def _extract_identifiers(expr: str) -> set[str]:
    expr = expr.strip()
    if not expr or expr == "0":
        return set()
    tree = ast.parse(expr, mode="eval")
    return {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}


class IconCb05SpeciationTests(unittest.TestCase):
    def test_cb05_speciation_and_cross_table_consistency(self) -> None:
        mw_path = _REPO_ROOT / "data" / "profiles" / "speciation" / "MolecularWeights.csv"
        with open(mw_path, "r", encoding="utf-8", newline="") as f:
            mw_species = {row["Specie"].strip() for row in csv.DictReader(f)}

        spec_path = _REPO_ROOT / "data" / "profiles" / "speciation" / "Speciation_profile_ICON_ART_CB05.csv"
        with open(spec_path, "r", encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f, delimiter=";"))

        header = rows[0]
        self.assertEqual(header[0], "ID")
        spec_cols = header[1:]
        self.assertEqual(len(spec_cols), 27)
        self.assertEqual(set(spec_cols), set(gie.ICON_CB05_SPECIES_VARS.values()))
        for vname in spec_cols:
            self.assertIn(vname, _ICON_SPECIES_SPEC)

        spec_map: dict[str, dict[str, str]] = {}
        for row in rows[3:]:
            if not row:
                continue
            self.assertEqual(len(row), len(header), f"Row {row[0]} column count mismatch")
            eid = row[0].strip()
            spec_map[eid] = dict(zip(spec_cols, [c.strip() for c in row[1:]]))

            for col_name, expr in spec_map[eid].items():
                for tok in _extract_identifiers(expr):
                    self.assertIn(
                        tok,
                        mw_species,
                        f"{eid}.{col_name}: token {tok!r} missing from MolecularWeights.csv",
                    )

            if eid in ("E001", "E009", "E190"):
                self.assertEqual(spec_map[eid]["emi_no"], "0.9*nox_no")
                self.assertEqual(spec_map[eid]["emi_nox"], "0.1*nox_no")
            elif eid.startswith("E8") and spec_map[eid]["emi_nox"] != "0":
                self.assertEqual(spec_map[eid]["emi_no"], "0.9*nox_no2")
                self.assertEqual(spec_map[eid]["emi_nox"], "0.1*nox_no2")

        ei_path = _REPO_ROOT / "conf" / "EI_configuration_ICON_ART_CB05_2023.csv"
        with open(ei_path, "r", encoding="utf-8", newline="") as f:
            ei_rows = list(csv.DictReader(f, delimiter=";"))

        for row in ei_rows:
            eid = row["p_speciation"].strip()
            self.assertIn(eid, spec_map, f"Missing p_speciation {eid!r} for {row['ei']}/{row['sector']}")
            pols = {p.strip() for p in row["pollutants"].split(",") if p.strip()}
            for p in pols:
                self.assertIn(
                    p,
                    mw_species,
                    f"EI {row['ei']}/{row['sector']} pollutant {p!r} missing from MolecularWeights.csv",
                )
            used_tokens = set()
            for expr in spec_map[eid].values():
                used_tokens.update(_extract_identifiers(expr))
            missing_in_ei = used_tokens - pols
            self.assertFalse(
                missing_in_ei,
                f"EI {row['ei']}/{row['sector']} ({eid}) uses {missing_in_ei} absent from pollutants list",
            )

        ship_rows = [r for r in ei_rows if r["ei"].startswith("CAMS-GLOB-SHIP")]
        self.assertEqual(len(ship_rows), 1, "Ship emissions must not be duplicated")

    def test_resolve_mechanism_spec(self) -> None:
        sv_t, _, conf_t, csv_t, spec_t = gie._resolve_mechanism_spec("tracer")
        self.assertEqual(len(sv_t), 11)
        self.assertEqual(conf_t, "hermes_ICON_ART_2023.conf")
        self.assertEqual(csv_t, "EI_configuration_ICON_ART_2023.csv")
        self.assertEqual(spec_t, "Speciation_profile_ICON_ART.csv")

        sv_c, pos_c, conf_c, csv_c, spec_c = gie._resolve_mechanism_spec("cb05")
        self.assertEqual(len(sv_c), 27)
        self.assertIn("NO", sv_c)
        self.assertIn("PAR", sv_c)
        self.assertIn("DMS", sv_c)
        self.assertIn("HCHO", pos_c)
        self.assertEqual(conf_c, "hermes_ICON_ART_CB05_2023.conf")
        self.assertEqual(csv_c, "EI_configuration_ICON_ART_CB05_2023.csv")
        self.assertEqual(spec_c, "Speciation_profile_ICON_ART_CB05.csv")

        with self.assertRaises(ValueError):
            gie._resolve_mechanism_spec("invalid")

    def test_resolve_vertical_spec(self) -> None:
        csv_s, vdesc_s = gie._resolve_vertical_spec("EI_configuration_ICON_ART_CB05_2023.csv", "surface")
        self.assertEqual(csv_s, "EI_configuration_ICON_ART_CB05_2023.csv")
        self.assertEqual(vdesc_s, "Surface_1layers_vertical_description.csv")

        csv_e, vdesc_e = gie._resolve_vertical_spec("EI_configuration_ICON_ART_CB05_2023.csv", "elevated")
        self.assertEqual(csv_e, "EI_configuration_ICON_ART_CB05_2023_elevated.csv")
        self.assertEqual(vdesc_e, "WRF_50lev_kemit8_vertical_description.csv")

        with self.assertRaises(ValueError):
            gie._resolve_vertical_spec("EI_configuration_ICON_ART_CB05_2023.csv", "bad")


if __name__ == "__main__":
    unittest.main()
