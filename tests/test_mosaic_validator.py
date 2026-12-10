import csv
from pathlib import Path
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]
CLI_DIR = REPO_ROOT / "cli"
if str(CLI_DIR) not in sys.path:
    sys.path.insert(0, str(CLI_DIR))

from validate_mosaic import _check_dedup_and_speciation, _check_taxonomic_orthogonality, _read_speciation_table


class TestMosaicValidator(unittest.TestCase):
    def _write_csv(self, path: Path, rows: list[list[str]]) -> None:
        with open(path, "w", encoding="utf-8", newline="") as f:
            csv.writer(f, delimiter=";").writerows(rows)

    def test_pro_fff_ch4_rejected_when_children_active(self):
        rows = [
            {"ei": "EDGAR_2024_GHG", "sector": "pro_fff", "active": "1", "pollutants": "co2,ch4"},
            {"ei": "EDGAR_2024_GHG", "sector": "pro_oil", "active": "1", "pollutants": "ch4"},
        ]
        res = _check_taxonomic_orthogonality(rows)
        self.assertFalse(res.passed)
        self.assertTrue(any("pro_fff" in e and "ch4" in e for e in res.errors))

    def test_pro_fff_co2_only_passes(self):
        rows = [
            {"ei": "EDGAR_2024_GHG", "sector": "pro_fff", "active": "1", "pollutants": "co2"},
            {"ei": "EDGAR_2024_GHG", "sector": "pro_oil", "active": "1", "pollutants": "ch4"},
        ]
        res = _check_taxonomic_orthogonality(rows)
        self.assertTrue(res.passed)

    def test_operational_vs_aqaba_mode_speciation(self):
        oper_spec = _read_speciation_table(
            REPO_ROOT / "data" / "profiles" / "speciation" / "Speciation_profile_radm2_madesorgam_WRF_CHEM_OPER.csv"
        )
        aqaba_spec = _read_speciation_table(
            REPO_ROOT / "data" / "profiles" / "speciation" / "Speciation_profile_radm2_madesorgam_WRF_CHEM_AQABA.csv"
        )
        rows = [
            {"ei": "caseiro", "sector": "", "active": "1", "pollutants": "bc", "p_speciation": "E199"},
            {"ei": "EDGARv81_AP", "sector": "ags", "active": "1", "pollutants": "nh3", "p_speciation": "E833"},
        ]
        self.assertTrue(_check_dedup_and_speciation(rows, oper_spec, "operational").passed)
        self.assertFalse(_check_dedup_and_speciation(rows, aqaba_spec, "operational").passed)
        self.assertTrue(_check_dedup_and_speciation(rows, aqaba_spec, "legacy_aqaba_2017").passed)
        self.assertFalse(_check_dedup_and_speciation(rows, oper_spec, "legacy_aqaba_2017").passed)

    def test_aqaba_conf_resolves_legacy_speciation_section(self):
        from validate_mosaic import validate_mosaic

        rep = validate_mosaic(
            cross_table=REPO_ROOT / "conf" / "EI_configuration_AQABA_WRF_Chem_2017.csv",
            conf_path=REPO_ROOT / "conf" / "hermes_AQABA_2017.conf",
            mosaic_mode="auto",
            target_date="2017-07-15",
        )
        self.assertEqual(rep.mode, "legacy_aqaba_2017")
        c2 = next(c for c in rep.checks if c.name == "2_cross_inventory_dedup_and_speciation")
        self.assertTrue(c2.passed, msg=c2.errors)

    def test_shipping_double_count_rejected(self):
        rows = [
            {"ei": "CAMS-GLOB-SHIP_v32", "sector": "", "active": "1", "pollutants": "co", "p_speciation": "E190"},
            {"ei": "EDGARv81_AP", "sector": "tnr_ship", "active": "1", "pollutants": "co", "p_speciation": "E855"},
        ]
        res = _check_dedup_and_speciation(rows, {}, "operational")
        self.assertFalse(res.passed)
        self.assertTrue(any("tnr_ship" in e for e in res.errors))

    def test_ec_double_counting_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            sp_path = Path(td) / "spec.csv"
            self._write_csv(
                sp_path,
                [
                    ["ID", "E_ECJ", "E_ECI", "E_NH3"],
                    ["E836", "0.8*(pm25-oc)+bc", "0.2*(pm25-oc)", "nh3"],
                ],
            )
            sp = _read_speciation_table(sp_path)
            res = _check_dedup_and_speciation([], sp, "operational")
            self.assertFalse(res.passed)

    def test_flaring_and_shipping_mutual_exclusion_rejected(self):
        rows = [
            {"ei": "caseiro", "sector": "", "active": "1", "pollutants": "bc", "p_speciation": "E199"},
            {"ei": "viirs_flaring", "sector": "", "active": "1", "pollutants": "bc", "p_speciation": "E199"},
            {"ei": "CAMS-GLOB-SHIP_v32", "sector": "", "active": "1", "pollutants": "co", "p_speciation": "E190"},
            {"ei": "CAMS-GLOB-SHIP_v33", "sector": "", "active": "1", "pollutants": "co", "p_speciation": "E190"},
        ]
        res = _check_dedup_and_speciation(rows, {}, "operational")
        self.assertFalse(res.passed)
        self.assertTrue(any("Flaring double-count" in e for e in res.errors))
        self.assertTrue(any("Shipping version double-count" in e for e in res.errors))

    def test_iasi_v4_rejects_unmasked_edgar_nh3_and_legacy_iasi(self):
        oper_spec = _read_speciation_table(
            REPO_ROOT / "data" / "profiles" / "speciation" / "Speciation_profile_radm2_madesorgam_WRF_CHEM_OPER.csv"
        )
        rows = [
            {"ei": "iasi", "sector": "", "active": "1", "pollutants": "nh3", "p_speciation": "E098"},
            {"ei": "IASI_NH3_v4", "sector": "industrial", "active": "1", "pollutants": "nh3", "p_speciation": "E098"},
            {"ei": "EDGARv81_AP", "sector": "ags", "active": "1", "pollutants": "nox_no2,nh3,pm10,pm25", "p_speciation": "E833"},
        ]
        res = _check_dedup_and_speciation(rows, oper_spec, "operational")
        self.assertFalse(res.passed)
        self.assertTrue(any("NH3 point-source double-count" in e for e in res.errors))
        self.assertTrue(any("EDGARv81_AP;ags" in e for e in res.errors))

        clean_rows = [
            {"ei": "IASI_NH3_v4", "sector": "industrial", "active": "1", "pollutants": "nh3", "p_speciation": "E098"},
            {"ei": "EDGARv81_AP", "sector": "ags", "active": "1", "pollutants": "nox_no2,pm10,pm25", "p_speciation": "E4833"},
        ]
        res_ok = _check_dedup_and_speciation(clean_rows, oper_spec, "operational")
        self.assertTrue(res_ok.passed, msg=res_ok.errors)


if __name__ == "__main__":
    unittest.main()
