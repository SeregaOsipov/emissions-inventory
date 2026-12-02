import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import netCDF4 as nc
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
MODELS_ROOT = REPO_ROOT / "models" / "hermesv3_gr"
for p in (MODELS_ROOT, REPO_ROOT / "cli"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import hermesv3_gr.config.settings as settings
from hermesv3_gr.modules.regrid.regrid_conservative import (
    ConservativeRegrid,
    compute_grid_fingerprint,
    resolve_weight_cache_path,
    resolve_weight_cache_root,
)


def _write_regular_nc(
    path: Path,
    lat_min: float,
    lat_max: float,
    n_lat: int,
    lon_min: float,
    lon_max: float,
    n_lon: int,
    var_name: str = "emi",
    data: np.ndarray | None = None,
    reverse_lat: bool = False,
) -> None:
    dlat = (lat_max - lat_min) / n_lat
    dlon = (lon_max - lon_min) / n_lon
    lat = lat_min + (np.arange(n_lat) + 0.5) * dlat
    lon = lon_min + (np.arange(n_lon) + 0.5) * dlon
    lat_b = np.column_stack([lat - 0.5 * dlat, lat + 0.5 * dlat])
    lon_b = np.column_stack([lon - 0.5 * dlon, lon + 0.5 * dlon])
    if reverse_lat:
        lat = lat[::-1]
        lat_b = lat_b[::-1, ::-1]
    if data is None:
        data = np.ones((1, n_lat, n_lon), dtype=np.float32)

    with nc.Dataset(path, "w") as ds:
        ds.createDimension("lat", n_lat)
        ds.createDimension("lon", n_lon)
        ds.createDimension("nv", 2)
        ds.createDimension("time", 1)
        vlat = ds.createVariable("lat", "f4", ("lat",))
        vlat[:] = lat
        vlat.units = "degrees_north"
        vlat.bounds = "lat_bnds"
        vlat_b = ds.createVariable("lat_bnds", "f4", ("lat", "nv"))
        vlat_b[:] = lat_b

        vlon = ds.createVariable("lon", "f4", ("lon",))
        vlon[:] = lon
        vlon.units = "degrees_east"
        vlon.bounds = "lon_bnds"
        vlon_b = ds.createVariable("lon_bnds", "f4", ("lon", "nv"))
        vlon_b[:] = lon_b

        v = ds.createVariable(var_name, "f4", ("time", "lat", "lon"))
        v[:] = data
        v.coordinates = "lat lon"


class _DummyGrid:
    def __init__(self, coords_path: Path, full_nx: int, full_ny: int, size: int, rank: int):
        self.coords_netcdf_file = str(coords_path)
        self.grid_type = "regular"
        self.full_shape = (1, 1, full_nx, full_ny)
        self.x_lower_bound = 0
        self.x_upper_bound = full_nx
        y_len = full_ny // size
        rem = full_ny % size
        if rank < rem:
            self.y_lower_bound = rank * (y_len + 1)
            self.y_upper_bound = (rank + 1) * (y_len + 1)
        else:
            self.y_lower_bound = rank * y_len + rem
            self.y_upper_bound = (rank + 1) * y_len + rem
        self.shape = (1, 1, full_nx, self.y_upper_bound - self.y_lower_bound)

    @staticmethod
    def create_esmf_grid_from_file(file_name, sphere=True):
        import esmpy as ESMF
        return ESMF.Grid(
            filename=file_name,
            filetype=ESMF.FileFormat.GRIDSPEC,
            is_sphere=sphere,
            add_corner_stagger=True,
        )


class WeightCacheTests(unittest.TestCase):
    def setUp(self):
        settings.log_level = 0
        settings.precision = np.float64
        settings.comm = None
        settings.rank = 0
        settings.size = 1
        settings.write_log = lambda *a, **kw: None
        settings.write_time = lambda *a, **kw: None

    def test_grid_fingerprint_and_cache_root_resolution(self):
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            a1 = tpath / "edgar_ap.nc"
            a2 = tpath / "edgar_ghg.nc"
            rev = tpath / "rev_lat.nc"
            fine = tpath / "fine.nc"
            _write_regular_nc(a1, -90, 90, 18, -180, 180, 36)
            _write_regular_nc(a2, -90, 90, 18, -180, 180, 36, var_name="ch4")
            _write_regular_nc(rev, -90, 90, 18, -180, 180, 36, reverse_lat=True)
            _write_regular_nc(fine, -90, 90, 36, -180, 180, 72)

            self.assertEqual(
                compute_grid_fingerprint(str(a1), is_sphere=True),
                compute_grid_fingerprint(str(a2), is_sphere=True),
            )
            self.assertNotEqual(
                compute_grid_fingerprint(str(a1), is_sphere=True),
                compute_grid_fingerprint(str(rev), is_sphere=True),
            )
            self.assertNotEqual(
                compute_grid_fingerprint(str(a1), is_sphere=True),
                compute_grid_fingerprint(str(fine), is_sphere=True),
            )

            domain_aux = tpath / "HERMES_OUT" / "auxiliary_files" / "WRF_CHEM_lcc_10km"
            self.assertEqual(
                Path(resolve_weight_cache_root(str(domain_aux))),
                tpath / "HERMES_OUT" / "auxiliary_files" / "weight_cache",
            )
            isolated_aux = tpath / "isolated_aux"
            self.assertEqual(
                Path(resolve_weight_cache_root(str(isolated_aux))),
                isolated_aux / "weight_cache",
            )
            with patch.dict(os.environ, {"HERMES_WEIGHT_CACHE_DIR": str(tpath / "override_cache")}):
                self.assertEqual(
                    Path(resolve_weight_cache_root(str(domain_aux))),
                    tpath / "override_cache",
                )

    def test_real_inventories_share_geometry_hashes_when_staged(self):
        ds_root = Path("/HDD1/Data/emissions/hermes/datasets")
        edgar_ap = ds_root / "EDGAR/v81_AP/hermes_pp/yearly_mean/bc_ene/bc_2022.nc"
        edgar_ghg = ds_root / "EDGAR/2024_GHG/hermes_pp/yearly_mean/ch4_ene/ch4_2023.nc"
        htap = ds_root / "OMI-HTAP/hermesv3_gr_pp/monthly_mean/so2_elevated/so2_201701.nc"
        cams_ship = ds_root / "cams_glob_shipv32/daily_mean/ash/ash_20220101.nc"
        if not all(p.is_file() for p in (edgar_ap, edgar_ghg, htap, cams_ship)):
            self.skipTest("Real HERMES datasets not mounted on this host")

        self.assertEqual(
            compute_grid_fingerprint(str(edgar_ap), is_sphere=True),
            compute_grid_fingerprint(str(edgar_ghg), is_sphere=True),
        )
        self.assertEqual(
            compute_grid_fingerprint(str(edgar_ap), is_sphere=True),
            compute_grid_fingerprint(str(htap), is_sphere=True),
        )
        self.assertNotEqual(
            compute_grid_fingerprint(str(edgar_ap), is_sphere=True),
            compute_grid_fingerprint(str(cams_ship), is_sphere=True),
        )

    def test_rank_independent_read_and_start_regridding_across_sizes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            src_nc = tpath / "src.nc"
            dst_coords = tpath / "dst.nc"
            wm_nc = tpath / "Weight_Matrix_test.nc"

            rng = np.random.default_rng(42)
            src_data = rng.uniform(0.1, 10.0, size=(1, 6, 8)).astype(np.float64)
            _write_regular_nc(src_nc, -90, 90, 6, -180, 180, 8, var_name="bc", data=src_data)
            _write_regular_nc(dst_coords, -30, 30, 4, -40, 40, 7, var_name="var_aux")

            # Synthetic canonical weight matrix for dst (4x7 = 28 cells) leaving cell row=10 unmapped (0 weights)
            rows, cols, weights = [], [], []
            for r in range(28):
                if r == 10:
                    continue
                c0 = (r * 3) % 48
                c1 = (r * 3 + 5) % 48
                rows.extend([r + 1, r + 1])
                cols.extend([c0 + 1, c1 + 1])
                weights.extend([0.35, 0.65])
            with nc.Dataset(wm_nc, "w") as wds:
                wds.createDimension("n_s", len(rows))
                wds.createVariable("row", "i4", ("n_s",))[:] = rows
                wds.createVariable("col", "i4", ("n_s",))[:] = cols
                wds.createVariable("S", "f8", ("n_s",))[:] = weights

            pollutant_dicts = [{"path": str(src_nc), "name": "bc"}]
            masking = SimpleNamespace(regrid_mask=None, scale_mask=None)

            def run_for_size(sz: int) -> np.ndarray:
                full = np.empty((4, 7), dtype=np.float64)
                for rk in range(sz):
                    settings.size = sz
                    settings.rank = rk
                    grid = _DummyGrid(dst_coords, 4, 7, size=sz, rank=rk)
                    rg = ConservativeRegrid(pollutant_dicts, str(wm_nc), grid, "global", masking=masking)
                    out = rg.start_regridding()[0]["data"]
                    full[grid.x_lower_bound:grid.x_upper_bound, grid.y_lower_bound:grid.y_upper_bound] = out
                return full

            ref = run_for_size(1)
            self.assertEqual(ref.reshape(-1)[10], 0.0)
            for sz in (3, 4, 7):
                stitched = run_for_size(sz)
                self.assertEqual(np.max(np.abs(stitched - ref)), 0.0)

    def test_cropped_esmf_create_weight_matrix_matches_full_esmf(self):
        import esmpy as ESMF

        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            src_nc = tpath / "global_src.nc"
            dst_coords = tpath / "dst_coords.nc"
            wm_full = tpath / "wm_full.nc"

            _write_regular_nc(src_nc, -90.0, 90.0, 36, -180.0, 180.0, 72, var_name="bc")
            _write_regular_nc(dst_coords, 15.0, 35.0, 8, 35.0, 60.0, 10, var_name="var_aux")

            # Reference full-sphere ESMF weights
            sg = ESMF.Grid(filename=str(src_nc), filetype=ESMF.FileFormat.GRIDSPEC, is_sphere=True, add_corner_stagger=True)
            sf = ESMF.Field(sg, name="s")
            dg = ESMF.Grid(filename=str(dst_coords), filetype=ESMF.FileFormat.GRIDSPEC, is_sphere=False, add_corner_stagger=True)
            df = ESMF.Field(dg, name="d")
            rg_ref = ESMF.Regrid(sf, df, filename=str(wm_full), regrid_method=ESMF.RegridMethod.CONSERVE, unmapped_action=1)
            for o in (rg_ref, sf, df, sg, dg):
                o.destroy()

            wm_cached, dst_hash = resolve_weight_cache_path(
                str(tpath / "HERMES_OUT" / "auxiliary_files" / "dom_test"),
                str(src_nc),
                str(dst_coords),
                src_is_sphere=True,
                dst_is_sphere=False,
            )
            self.assertEqual(len(dst_hash), 16)
            grid = _DummyGrid(dst_coords, 8, 10, size=1, rank=0)
            rg = ConservativeRegrid(
                [{"path": str(src_nc), "name": "bc"}],
                wm_cached,
                grid,
                "global",
                masking=SimpleNamespace(regrid_mask=None, scale_mask=None),
            )
            self.assertTrue(os.path.isfile(wm_cached))
            self.assertEqual(rg.weight_matrix_file, wm_cached)

            with nc.Dataset(wm_cached) as cds, nc.Dataset(wm_full) as rds:
                self.assertEqual(getattr(cds, "hermes_canonical_weights"), 1)
                self.assertEqual(getattr(cds, "cropped"), 1)
                r_c, c_c, s_c = np.asarray(cds["row"][:]), np.asarray(cds["col"][:]), np.asarray(cds["S"][:])
                r_r, c_r, s_r = np.asarray(rds["row"][:]), np.asarray(rds["col"][:]), np.asarray(rds["S"][:])

            oc = np.lexsort((c_c, r_c))
            or_ = np.lexsort((c_r, r_r))
            self.assertTrue(np.array_equal(r_c[oc], r_r[or_]))
            self.assertTrue(np.array_equal(c_c[oc], c_r[or_]))
            self.assertLess(np.max(np.abs(s_c[oc] - s_r[or_])), 1e-14)

    def test_build_isolated_mpi_env_overrides_poisoned_conda_and_esmfmkfile(self):
        from generate_wrfchemi import build_isolated_mpi_env

        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            hermes_env = tpath / "py311_hermes"
            (hermes_env / "bin").mkdir(parents=True)
            (hermes_env / "lib").mkdir(parents=True)
            (hermes_env / "share" / "proj").mkdir(parents=True)
            (hermes_env / "share" / "gdal").mkdir(parents=True)
            (hermes_env / "share" / "udunits").mkdir(parents=True)
            hermes_py = hermes_env / "bin" / "python"
            hermes_py.write_text("", encoding="utf-8")
            hermes_esmf = hermes_env / "lib" / "esmf.mk"
            hermes_esmf.write_text("# mock esmf.mk\n", encoding="utf-8")
            (hermes_env / "share" / "udunits" / "udunits2.xml").write_text("<unit-system/>", encoding="utf-8")

            poisoned_env = {
                "PATH": "/opt/intel/oneapi/mpi/bin:/usr/bin",
                "LD_LIBRARY_PATH": "/opt/intel/oneapi/mpi/lib:/usr/lib",
                "I_MPI_PMI_LIBRARY": "/usr/lib64/libpmi.so",
                "_CONDA_SET_ESMFMKFILE": "1",
                "CONDA_PREFIX": "/tmp/fake_py312",
                "CONDA_PREFIX_1": "/tmp/fake_base",
                "CONDA_PROMPT_MODIFIER": "(py312) ",
                "ESMFMKFILE": "/tmp/fake_py312/lib/esmf.mk",
                "PROJ_DATA": "/tmp/fake_py312/share/proj",
                "PROJ_LIB": "/tmp/fake_py312/share/proj",
                "GDAL_DATA": "/tmp/fake_py312/share/gdal",
                "GDAL_DRIVER_PATH": "/tmp/fake_py312/lib/gdalplugins",
                "UDUNITS2_XML_PATH": "/tmp/fake_py312/share/udunits/udunits2.xml",
            }
            with patch.dict(os.environ, poisoned_env, clear=True):
                env = build_isolated_mpi_env(hermes_py, tpath / "repo")

            self.assertEqual(env["ESMFMKFILE"], str(hermes_esmf.resolve()))
            self.assertEqual(env["CONDA_PREFIX"], str(hermes_env.resolve()))
            self.assertEqual(env["CONDA_DEFAULT_ENV"], "py311_hermes")
            self.assertEqual(env["PROJ_DATA"], str((hermes_env / "share" / "proj").resolve()))
            self.assertEqual(env["PROJ_LIB"], str((hermes_env / "share" / "proj").resolve()))
            self.assertEqual(env["GDAL_DATA"], str((hermes_env / "share" / "gdal").resolve()))
            self.assertEqual(
                env["UDUNITS2_XML_PATH"],
                str((hermes_env / "share" / "udunits" / "udunits2.xml").resolve()),
            )
            self.assertNotIn("I_MPI_PMI_LIBRARY", env)
            self.assertNotIn("_CONDA_SET_ESMFMKFILE", env)
            self.assertNotIn("CONDA_PREFIX_1", env)
            self.assertNotIn("CONDA_PROMPT_MODIFIER", env)
            self.assertNotIn("GDAL_DRIVER_PATH", env)

    def test_read_weight_matrix_rejects_poisoned_row_sum(self):
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            src_nc = tpath / "src.nc"
            dst_coords = tpath / "dst.nc"
            wm_bad = tpath / "Weight_Matrix_bad.nc"
            wm_ok = tpath / "Weight_Matrix_ok.nc"

            _write_regular_nc(src_nc, -90, 90, 4, -180, 180, 4, var_name="bc")
            _write_regular_nc(dst_coords, -30, 30, 2, -40, 40, 2, var_name="var_aux")

            # Poisoned matrix: row_sum == 4.0 (4x duplicated weights)
            with nc.Dataset(wm_bad, "w") as wds:
                wds.createDimension("n_s", 4)
                wds.createVariable("row", "i4", ("n_s",))[:] = [1, 1, 1, 1]
                wds.createVariable("col", "i4", ("n_s",))[:] = [1, 2, 3, 4]
                wds.createVariable("S", "f8", ("n_s",))[:] = [1.0, 1.0, 1.0, 1.0]

            with nc.Dataset(wm_ok, "w") as wds:
                wds.createDimension("n_s", 2)
                wds.createVariable("row", "i4", ("n_s",))[:] = [1, 2]
                wds.createVariable("col", "i4", ("n_s",))[:] = [1, 2]
                wds.createVariable("S", "f8", ("n_s",))[:] = [0.6, 0.4]

            grid = _DummyGrid(dst_coords, 2, 2, size=1, rank=0)
            rg = ConservativeRegrid.__new__(ConservativeRegrid)
            rg.grid = grid

            rg.weight_matrix_file = str(wm_bad)
            with self.assertRaises(ValueError):
                rg.read_weight_matrix()

            rg.weight_matrix_file = str(wm_ok)
            weights = rg.read_weight_matrix()
            self.assertEqual(len(weights["S"]), 2)

    def test_sync_wrfchemi_geo_attributes_and_validate_mminlu_cen_lat(self):
        from generate_wrfchemi import sync_wrfchemi_geo_attributes, validate_hermes_output

        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            geo_nc = tpath / "geo_em.d01.nc"
            chemi_nc = tpath / "wrfchemi_d01"
            with nc.Dataset(geo_nc, "w") as gds:
                gds.createDimension("west_east", 4)
                gds.createDimension("south_north", 3)
                gds.MMINLU = "MODIFIED_IGBP_MODIS_NOAH"
                gds.NUM_LAND_CAT = np.int32(21)
                gds.CEN_LAT = np.float32(27.670593)
                gds.CEN_LON = np.float32(50.762512)
                gds.ISWATER = np.int32(17)
                gds.ISURBAN = np.int32(13)

            with nc.Dataset(chemi_nc, "w") as cds:
                cds.createDimension("Time", 1)
                cds.createDimension("west_east", 4)
                cds.createDimension("south_north", 3)
                cds.createDimension("emissions_zdim", 1)
                cds.MMINLU = "USGS"
                cds.NUM_LAND_CAT = np.int32(24)
                cds.CEN_LAT = np.float32(-2.840012)
                cds.CEN_LON = np.float32(-79.16)
                for i in range(30):
                    name = ["E_CO", "E_NO", "E_SO2"][i] if i < 3 else f"E_SP{i}"
                    cds.createVariable(name, "f4", ("Time", "emissions_zdim", "south_north", "west_east"))[:] = 0.1

            with self.assertRaises(ValueError):
                validate_hermes_output(chemi_nc, 4, 3, 1, expected_kemit=1, expected_mminlu="MODIFIED_IGBP_MODIS_NOAH")
            with self.assertRaises(ValueError):
                validate_hermes_output(chemi_nc, 4, 3, 1, expected_kemit=1, expected_cen_lat=27.670593)

            sync_wrfchemi_geo_attributes(chemi_nc, geo_nc)
            validate_hermes_output(
                chemi_nc,
                4,
                3,
                1,
                expected_kemit=1,
                expected_mminlu="MODIFIED_IGBP_MODIS_NOAH",
                expected_cen_lat=27.670593,
            )
            with nc.Dataset(chemi_nc, "r") as cds:
                self.assertEqual(str(cds.MMINLU), "MODIFIED_IGBP_MODIS_NOAH")
                self.assertEqual(int(cds.NUM_LAND_CAT), 21)
                self.assertAlmostEqual(float(cds.CEN_LAT), 27.670593, places=4)


if __name__ == "__main__":
    unittest.main()
