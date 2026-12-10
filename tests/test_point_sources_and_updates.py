import calendar
from datetime import datetime
from pathlib import Path
import sys
import tempfile
import unittest

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import box

REPO_ROOT = Path(__file__).resolve().parents[1]
PREPROC_DIR = REPO_ROOT / "preproc"
HERMES_PKG_ROOT = REPO_ROOT / "models" / "hermesv3_gr"
for p in (PREPROC_DIR, HERMES_PKG_ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from hermesv3_gr.modules.emision_inventories.point_source_emission_inventory import PointSourceEmissionInventory
from hermesv3_gr.modules.vertical.vertical import VerticalDistribution
from hermesv3_gr.tools.netcdf_tools import create_bounds
from cams_glob_ship_v33_preproc import load_shipping_voc_weights, resolve_corrected_lat_lon
from iasi_nh3_v4_preproc import haversine_mask_2d
from viirs_flaring_bc_preproc import compute_ef_g_m3, convert_annual_flares_to_point_df


class _DummyGrid:
    def __init__(self, lons: np.ndarray, lats: np.ndarray, dlon: float, dlat: float, area_m2: float = 1.0e8):
        self.n_lon = len(lons)
        self.n_lat = len(lats)
        geoms = []
        cell_ids = []
        cid = 0
        for lat in lats:
            for lon in lons:
                geoms.append(box(lon - 0.5 * dlon, lat - 0.5 * dlat, lon + 0.5 * dlon, lat + 0.5 * dlat))
                cell_ids.append(cid)
                cid += 1
        self._gdf = gpd.GeoDataFrame(
            {"Cell_ID": cell_ids, "FID": cell_ids},
            geometry=geoms,
            crs="EPSG:4326",
        )
        self.cell_area = np.full((self.n_lat, self.n_lon), float(area_m2), dtype=np.float64)

    def to_shapefile(self, full_grid: bool = False):
        return self._gdf


class TestPointSourcesAndUpdates(unittest.TestCase):
    def test_viirs_flaring_mass_conservation_best_and_cj2017(self):
        df = pd.DataFrame(
            {
                "flare_id": ["f1", "f2", "f3_zero"],
                "year": [2023, 2023, 2023],
                "lat": [25.5, 29.8, 24.0],
                "lon": [52.1, 47.9, 50.0],
                "upstream_class": ["oil", "gas", "mixed-unknown"],
                "bcm": [1.0, 2.0, 0.0],
            }
        )
        pt_best = convert_annual_flares_to_point_df(df, year=2023, ef_mode="best")
        self.assertEqual(len(pt_best), 2)
        sec_2023 = float(365 * 86400)
        # 3.0 BCM * 0.57 g/m3 = 3e9 m3 * 0.57e-3 kg/m3 = 1.71e6 kg BC/yr
        self.assertAlmostEqual(float(pt_best["Emis"].sum()) * sec_2023, 1.71e6, places=3)

        ef_cj = compute_ef_g_m3(pd.Series(["oil", "mixed-unknown", "gas"]), ef_mode="cj2017")
        self.assertGreater(ef_cj[0], ef_cj[1])
        self.assertLess(ef_cj[2], ef_cj[1])
        self.assertAlmostEqual(ef_cj[1], 0.57, delta=0.01)

    def test_iasi_haversine_mask_25km_exclusion(self):
        lats = np.arange(26.5, 28.51, 0.1)
        lons = np.arange(49.0, 50.51, 0.1)
        # Al Jubayl ~ (27.076, 49.570)
        mask = haversine_mask_2d(lats, lons, np.array([27.076]), np.array([49.570]), radius_km=25.0)
        self.assertGreater(int(mask.sum()), 12)
        j0 = int(np.argmin(np.abs(lats - 27.076)))
        i0 = int(np.argmin(np.abs(lons - 49.570)))
        self.assertTrue(bool(mask[j0, i0]))
        self.assertFalse(bool(mask[0, 0]))

    def test_point_source_multi_resolution_3d_profile_and_top_clamp(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            csv_path = td_path / "bc_2023.csv"
            pd.DataFrame(
                [
                    {"Source": "flareA", "Lat": 25.05, "Lon": 52.05, "Alt_Injection": 200.0, "Emis": 2.0, "Units": "kg.s-1"},
                    {"Source": "flareB", "Lat": 25.08, "Lon": 52.08, "Alt_Injection": 999.0, "Emis": 3.0, "Units": "kg.s-1"},
                    {"Source": "outside", "Lat": 10.0, "Lon": 10.0, "Alt_Injection": 200.0, "Emis": 100.0, "Units": "kg.s-1"},
                ]
            ).to_csv(csv_path, index=False)

            vout_path = td_path / "vert_out.csv"
            vout_path.write_text("Ilayer,height_magl\n1,50\n2,150\n3,300\n", encoding="utf-8")

            vprof_path = td_path / "Vertical_profile.csv"
            vprof_path.write_text("ID;layers;weights\nVTEST;50,150,300;0.1,0.4,0.5\n", encoding="utf-8")

            # Coarse grid (0.5 deg) and fine grid (0.1 deg) must conserve exact total mass = 5.0 kg/s
            for ddeg, area in [(0.5, 2.5e9), (0.1, 1.0e8)]:
                lons = np.arange(51.8, 52.4, ddeg)
                lats = np.arange(24.8, 25.4, ddeg)
                grid = _DummyGrid(lons, lats, dlon=ddeg, dlat=ddeg, area_m2=area)

                # Case A: 3D VerticalDistribution profile (VTEST)
                ei = PointSourceEmissionInventory.__new__(PointSourceEmissionInventory)
                ei.crs = "EPSG:4326"
                ei.location = None
                ei.area = None
                ei.grid = grid
                ei.source_type = "point"
                ei.pollutant_dicts = [{"name": "bc", "path": str(csv_path)}]
                ei.emissions = []
                ei.vertical = VerticalDistribution("VTEST", str(vprof_path), [50.0, 150.0, 300.0])
                ei.use_profile_vertical = True
                ei.do_regrid()
                ei.point_source_by_cell_2d()
                w = ei.vertical.calculate_weights()
                self.assertAlmostEqual(float(np.sum(w)), 1.0, places=6)
                # Integral over cell areas * vertical weights == exact 5.0 kg/s regardless of grid resolution
                total_mass_3d = float(np.sum(ei.emissions[0]["data"]) * area * np.sum(w))
                self.assertAlmostEqual(total_mass_3d, 5.0, places=5)

                # Case B: legacy Alt_Injection clamping when Alt_Injection (999m) > top output layer (300m)
                ei2 = PointSourceEmissionInventory.__new__(PointSourceEmissionInventory)
                ei2.crs = "EPSG:4326"
                ei2.location = None
                ei2.area = None
                ei2.grid = grid
                ei2.source_type = "point"
                ei2.pollutant_dicts = [{"name": "bc", "path": str(csv_path)}]
                ei2.emissions = []
                ei2.vertical = "custom"
                ei2.use_profile_vertical = False
                ei2.do_regrid()
                ei2.calculate_altitudes(str(vout_path))
                self.assertEqual(sorted(ei2.location["layer"].unique().tolist()), [2])
                ei2.point_source_by_cell()
                self.assertAlmostEqual(float(ei2.emissions[0]["data"].sum()) * area, 5.0, places=5)

    def test_cams_glob_ship_v33_lat_fix_and_voc_weights(self):
        shifted_lat = np.linspace(-89.85, 90.05, 1800, dtype=np.float32)
        raw_lon = np.linspace(-179.95, 179.95, 3600, dtype=np.float32)
        lat_fix, lon_fix, was_fixed = resolve_corrected_lat_lon(shifted_lat, raw_lon)
        self.assertTrue(was_fixed)
        self.assertAlmostEqual(float(lat_fix[0]), -89.95, places=6)
        self.assertAlmostEqual(float(lat_fix[-1]), 89.95, places=6)
        b_lat = create_bounds(lat_fix)
        self.assertAlmostEqual(float(np.asarray(b_lat).min()), -90.0, places=6)
        self.assertAlmostEqual(float(np.asarray(b_lat).max()), 90.0, places=6)
        self.assertAlmostEqual(float(lon_fix[0]), -179.95, places=6)
        self.assertAlmostEqual(float(lon_fix[-1]), 179.95, places=6)

        spec_xls = REPO_ROOT / "preproc" / "nmvoc" / "NMVOC_speciation_HTAP_v3.xls"
        weights = load_shipping_voc_weights(spec_xls)
        self.assertEqual(len(weights), 25)
        self.assertAlmostEqual(sum(weights.values()), 1.0, delta=1e-4)


if __name__ == "__main__":
    unittest.main()
