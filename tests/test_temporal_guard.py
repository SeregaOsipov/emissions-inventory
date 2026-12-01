from datetime import datetime
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import warnings

REPO_ROOT = Path(__file__).resolve().parents[1]
HERMES_PKG = REPO_ROOT / "models" / "hermesv3_gr"
CLI_DIR = REPO_ROOT / "cli"
if str(HERMES_PKG) not in sys.path:
    sys.path.insert(0, str(HERMES_PKG))
if str(CLI_DIR) not in sys.path:
    sys.path.insert(0, str(CLI_DIR))

from generate_wrfchemi import resolve_memory_aware_concurrency
from hermesv3_gr.config.config import Config
from hermesv3_gr.hermes import HermesGr


class _FakeEI:
    def __init__(self, inventory_name: str, sector: str, input_frequency: str):
        self.inventory_name = inventory_name
        self.sector = sector
        self.input_frequency = input_frequency


class TemporalGuardTests(unittest.TestCase):
    def test_hourly_25_with_daily_inventory_raises(self):
        emis = [_FakeEI("CAMS-GLOB-SHIP_v32", "", "daily"), _FakeEI("EDGARv81_AP", "tro", "yearly")]
        with self.assertRaises(ValueError) as ctx:
            HermesGr.validate_temporal_input_alignment(
                emis, datetime(2026, 11, 26, 0, 0), "hourly", 25, 1, allow_frozen_inputs=False
            )
        self.assertIn("CAMS-GLOB-SHIP_v32", str(ctx.exception))
        self.assertIn("2 calendar days", str(ctx.exception))

    def test_hourly_24_from_00z_with_daily_inventory_passes(self):
        emis = [_FakeEI("CAMS-GLOB-SHIP_v32", "", "daily"), _FakeEI("GFASv12", "", "daily")]
        violations = HermesGr.validate_temporal_input_alignment(
            emis, datetime(2026, 11, 26, 0, 0), "hourly", 24, 1, allow_frozen_inputs=False
        )
        self.assertEqual(violations, [])

    def test_hourly_24_from_12z_crosses_midnight_and_raises(self):
        emis = [_FakeEI("GFASv12", "", "daily")]
        with self.assertRaises(ValueError):
            HermesGr.validate_temporal_input_alignment(
                emis, datetime(2026, 11, 26, 12, 0), "hourly", 24, 1, allow_frozen_inputs=False
            )

    def test_daily_2_with_daily_inventory_raises(self):
        emis = [_FakeEI("GFASv12", "", "daily")]
        with self.assertRaises(ValueError):
            HermesGr.validate_temporal_input_alignment(
                emis, datetime(2023, 5, 15, 0, 0), "daily", 2, 1, allow_frozen_inputs=False
            )

    def test_daily_1_with_daily_inventory_passes(self):
        emis = [_FakeEI("GFASv12", "", "daily"), _FakeEI("OMI-HTAPv2", "elevated", "monthly")]
        violations = HermesGr.validate_temporal_input_alignment(
            emis, datetime(2023, 5, 15, 0, 0), "daily", 1, 1, allow_frozen_inputs=False
        )
        self.assertEqual(violations, [])

    def test_daily_crossing_month_with_monthly_inventory_raises(self):
        emis = [_FakeEI("OMI-HTAPv2", "elevated", "monthly"), _FakeEI("EDGARv81_AP", "ene", "yearly")]
        with self.assertRaises(ValueError) as ctx:
            HermesGr.validate_temporal_input_alignment(
                emis, datetime(2023, 5, 31, 0, 0), "daily", 2, 1, allow_frozen_inputs=False
            )
        self.assertIn("OMI-HTAPv2:elevated", str(ctx.exception))
        self.assertIn("2 calendar months", str(ctx.exception))

    def test_daily_within_same_month_with_monthly_and_yearly_passes(self):
        emis = [_FakeEI("OMI-HTAPv2", "elevated", "monthly"), _FakeEI("EDGARv81_AP", "ene", "yearly")]
        violations = HermesGr.validate_temporal_input_alignment(
            emis, datetime(2023, 5, 15, 0, 0), "daily", 5, 1, allow_frozen_inputs=False
        )
        self.assertEqual(violations, [])

    def test_hourly_48_with_only_yearly_inventories_passes(self):
        emis = [_FakeEI("EDGARv81_AP", "tro", "yearly"), _FakeEI("EDGAR_2024_GHG", "ene", "yearly")]
        violations = HermesGr.validate_temporal_input_alignment(
            emis, datetime(2026, 11, 26, 0, 0), "hourly", 48, 1, allow_frozen_inputs=False
        )
        self.assertEqual(violations, [])

    def test_allow_frozen_inputs_warns_instead_of_raising(self):
        emis = [_FakeEI("CAMS-GLOB-SHIP_v32", "", "daily"), _FakeEI("OMI-HTAPv2", "surface", "monthly")]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            violations = HermesGr.validate_temporal_input_alignment(
                emis, datetime(2023, 5, 15, 0, 0), "daily", 46, 1, allow_frozen_inputs=True
            )
        self.assertEqual(len(violations), 2)
        self.assertTrue(any("CAMS-GLOB-SHIP_v32" in str(w.message) for w in caught))

    def test_config_exposes_allow_frozen_inputs_flag(self):
        old_argv = sys.argv
        try:
            sys.argv = [
                "hermes.py",
                "-c", str(REPO_ROOT / "conf" / "hermes_THOFA_2023.conf"),
                "--allow_frozen_inputs", "True",
            ]
            cfg = Config()
            self.assertTrue(cfg.options.allow_frozen_inputs)
        finally:
            sys.argv = old_argv

    def test_memory_aware_concurrency_clamps_cold_and_warm_hosts(self):
        with tempfile.TemporaryDirectory() as tmp:
            aux_cold = Path(tmp) / "cold"
            aux_cold.mkdir()
            aux_warm = Path(tmp) / "warm"
            aux_warm.mkdir()
            for inv in ("caseiro", "EDGARv81_AP", "CAMS-GLOB-SHIP_v32"):
                (aux_warm / f"Weight_Matrix_{inv}_4.nc").touch()

            # 80 GiB available, cold -> usable=68 -> 68//4.5 = 15 >= 6 -> stays 6 ranks; warm auto -> 68//(6*4)=2
            with patch("generate_wrfchemi.get_available_memory_gb", return_value=80.0), patch("os.cpu_count", return_value=48):
                t, w, info = resolve_memory_aware_concurrency(6, "auto", aux_cold, expected_nx=450)
                self.assertTrue(info["cold"])
                self.assertEqual(t, 6)
                self.assertEqual(w, 2)  # 68 // (6*4) = 2

                t_w, w_w, info_w = resolve_memory_aware_concurrency(4, "auto", aux_warm, expected_nx=450)
                self.assertFalse(info_w["cold"])
                self.assertEqual(t_w, 4)
                self.assertEqual(w_w, 4)  # min(68//16=4, 24//4=6) = 4

            # 32 GiB host, cold -> usable=20 -> 20//4.5 = 4 ranks max (clamped from 6); warm auto -> 20//(4*4)=1
            with patch("generate_wrfchemi.get_available_memory_gb", return_value=32.0), patch("os.cpu_count", return_value=24):
                t_32, w_32, info_32 = resolve_memory_aware_concurrency(6, "auto", aux_cold, expected_nx=450)
                self.assertEqual(t_32, 4)
                self.assertEqual(w_32, 1)

            # 16 GiB host, cold -> usable=4 -> clamped to 1 rank, 1 worker
            with patch("generate_wrfchemi.get_available_memory_gb", return_value=16.0), patch("os.cpu_count", return_value=8):
                t_16, w_16, _ = resolve_memory_aware_concurrency(6, 4, aux_cold, expected_nx=450)
                self.assertEqual(t_16, 1)
                self.assertEqual(w_16, 1)


if __name__ == "__main__":
    unittest.main()
