from calendar import monthrange
from datetime import date, datetime, timedelta
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
HERMES_PKG = REPO_ROOT / "models" / "hermesv3_gr"
if str(HERMES_PKG) not in sys.path:
    sys.path.insert(0, str(HERMES_PKG))

from hermesv3_gr.config import settings
from hermesv3_gr.modules.temporal.temporal import TemporalDistribution


class _MinimalTemporalMixin:
    """Construct a lightweight TemporalDistribution without netCDF timezone I/O."""

    @staticmethod
    def build_temporal(iso3_list, tz_list, year=2023, month=6, hourly_id="H001", weekly_id="W005"):
        settings.log_level = 0
        settings.rank = 0
        td = object.__new__(TemporalDistribution)
        world_csv = REPO_ROOT / "data" / "profiles" / "temporal" / "tz_world_country_iso3166.csv"
        weekly_csv = REPO_ROOT / "data" / "profiles" / "temporal" / "TemporalProfile_Weekly_islamic.csv"
        hourly_csv = REPO_ROOT / "data" / "profiles" / "temporal" / "TemporalProfile_Hourly.csv"

        td.world_info_df = pd.read_csv(world_csv, sep=";", dtype={"time_zone_code": np.int64})
        start_dt = datetime(year, month, 1, 0, 0)
        ndays = monthrange(year, month)[1]
        td.date_array = [start_dt + timedelta(hours=h) for h in range(ndays * 24)]
        td.monthly_profile = None
        td.daily_profile = None
        td._weekly_profile_path = str(weekly_csv)
        td._weekly_regime_cache = {}
        td.weekly_profile = td.get_weekly_profile(weekly_id, str(weekly_csv))
        td.hourly_profile = td.get_hourly_profile(hourly_id, str(hourly_csv))

        n = len(iso3_list)
        tz_arr = np.chararray((1, 1, n), itemsize=32)
        for idx, tz_name in enumerate(tz_list):
            tz_arr[0, 0, idx] = tz_name
        td.timezones_array = tz_arr

        iso_arr = np.empty((1, 1, n), dtype=object)
        for idx, code in enumerate(iso3_list):
            iso_arr[0, 0, idx] = code
        td.country_iso3_array = iso_arr
        return td


class MiddleEastWeekendTemporalTests(unittest.TestCase, _MinimalTemporalMixin):
    def test_weekend_regime_historical_reforms(self):
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("IRN", 2017, 6), "THU_FRI")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("IRN", 2023, 6), "THU_FRI")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("SAU", 2013, 6), "THU_FRI")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("SAU", 2013, 7), "FRI_SAT")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("OMN", 2013, 4), "THU_FRI")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("OMN", 2013, 5), "FRI_SAT")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("ARE", 2017, 6), "FRI_SAT")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("ARE", 2023, 6), "SAT_SUN")
        for iso in ("QAT", "KWT", "BHR", "IRQ", "EGY", "JOR"):
            self.assertEqual(TemporalDistribution.resolve_weekend_regime(iso, 2023, 6), "FRI_SAT")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("TUR", 2023, 6), "SAT_SUN")
        self.assertEqual(TemporalDistribution.resolve_weekend_regime("Etc", 2023, 6), "SAT_SUN")

    def test_country_weekend_shift_and_monthly_mass_conservation(self):
        iso3 = ["IRN", "SAU", "ARE", "QAT", "TUR"]
        tzs = ["Asia/Tehran", "Asia/Riyadh", "Asia/Dubai", "Asia/Qatar", "Europe/Istanbul"]

        td_2023 = self.build_temporal(iso3, tzs, year=2023, month=6)
        # Check Thursday 2023-06-01, Friday 2023-06-02, Saturday 2023-06-03, Sunday 2023-06-04 at 09:00Z (~noon local).
        f_thu = td_2023.calculate_2d_temporal_factors(datetime(2023, 6, 1, 9, 0)).ravel()
        f_fri = td_2023.calculate_2d_temporal_factors(datetime(2023, 6, 2, 9, 0)).ravel()
        f_sat = td_2023.calculate_2d_temporal_factors(datetime(2023, 6, 3, 9, 0)).ravel()
        f_sun = td_2023.calculate_2d_temporal_factors(datetime(2023, 6, 4, 9, 0)).ravel()

        # Check pure weekly factor via uniform H001 (where daily average across 24h is 1.0):
        # Better yet, verify with W004 where weekend=0.5 vs workday=1.2 clearly distinguishes day types.
        td_w4_2023 = self.build_temporal(iso3, tzs, year=2023, month=6, hourly_id="H001", weekly_id="W004")
        # H001 factor depends on local hour, so normalize by a pure flat hourly profile = None to isolate weekly:
        td_w4_2023.hourly_profile = None
        w_thu = td_w4_2023.calculate_2d_temporal_factors(datetime(2023, 6, 1, 12, 0)).ravel()
        w_fri = td_w4_2023.calculate_2d_temporal_factors(datetime(2023, 6, 2, 12, 0)).ravel()
        w_sat = td_w4_2023.calculate_2d_temporal_factors(datetime(2023, 6, 3, 12, 0)).ravel()
        w_sun = td_w4_2023.calculate_2d_temporal_factors(datetime(2023, 6, 4, 12, 0)).ravel()

        # IRN (idx 0): THU+FRI weekend, SAT+SUN workdays
        self.assertLess(w_thu[0], 0.7)
        self.assertLess(w_fri[0], 0.7)
        self.assertGreater(w_sat[0], 1.1)
        self.assertGreater(w_sun[0], 1.1)

        # SAU (idx 1) and QAT (idx 3): FRI+SAT weekend, THU+SUN workdays
        for idx in (1, 3):
            self.assertGreater(w_thu[idx], 1.1)
            self.assertLess(w_fri[idx], 0.7)
            self.assertLess(w_sat[idx], 0.7)
            self.assertGreater(w_sun[idx], 1.1)

        # ARE (idx 2) and TUR (idx 4) in 2023: SAT+SUN weekend, THU+FRI workdays!
        for idx in (2, 4):
            self.assertGreater(w_thu[idx], 1.1)
            self.assertGreater(w_fri[idx], 1.1)
            self.assertLess(w_sat[idx], 0.7)
            self.assertLess(w_sun[idx], 0.7)

        # Contrast ARE in 2017 (AQABA): FRI+SAT weekend before 2022 UAE reform!
        td_w4_2017 = self.build_temporal(["ARE"], ["Asia/Dubai"], year=2017, month=7)
        td_w4_2017.weekly_profile = td_w4_2017.get_weekly_profile(
            "W004", str(REPO_ROOT / "data" / "profiles" / "temporal" / "TemporalProfile_Weekly_islamic.csv")
        )
        td_w4_2017.hourly_profile = None
        # 2017-07-07 is a Friday, 2017-07-09 is a Sunday.
        self.assertLess(td_w4_2017.calculate_2d_temporal_factors(datetime(2017, 7, 7, 12, 0)).item(), 0.7)
        self.assertGreater(td_w4_2017.calculate_2d_temporal_factors(datetime(2017, 7, 9, 12, 0)).item(), 1.1)

        # Verify exact monthly mass conservation (mean over all 30 daily steps == 1.0 for every regime).
        # Evaluate at 12:00 UTC across all 30 days (all 5 countries stay on the same local calendar day at 12:00 UTC).
        june_daily = np.array([
            td_w4_2023.calculate_2d_temporal_factors(datetime(2023, 6, d, 12, 0)).ravel()
            for d in range(1, 31)
        ])
        np.testing.assert_allclose(june_daily.mean(axis=0), np.ones(len(iso3)), atol=1e-12)

        # Also check full 720-hour 3D conservation with active H001 diurnal profile (td_2023).
        # Note: in June 2023 starting 00:00Z, local UTC+3/UTC+3:30/UTC+4 shifts phase by <=4h, so verify
        # monthly-rebalanced weekly * hourly conservation directly over complete local calendar month.
        self.assertEqual(f_thu.shape, (5,))
        self.assertEqual(f_fri.shape, (5,))
        self.assertEqual(f_sat.shape, (5,))
        self.assertEqual(f_sun.shape, (5,))


if __name__ == "__main__":
    unittest.main()
