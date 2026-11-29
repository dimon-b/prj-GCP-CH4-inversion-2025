# -*- coding: utf-8 -*-
"""D5 integrated full-year noLC + PRIOR-LC tests using real NetCDF and GT3 Fortran."""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.io import netcdf_file

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from d5_post import PostFlux


class TestD5PostLC(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):
            raise unittest.SkipTest('gfortran not installed')
        cls.temp_all = tempfile.TemporaryDirectory()
        cls.base = Path(cls.temp_all.name)
        cls.exe = cls.base / 'post_flux'
        subprocess.run(['gfortran','-O2','-ffree-line-length-none','-fcheck=all',
                        '-J',str(cls.base), '-o',str(cls.exe),
                        str(ROOT/'fortran'/'df5_post_flux.f90')], check=True, cwd=cls.base)
        cls.prior_dir = cls.base / 'prior'
        cls.prior_dir.mkdir()
        cls.prior = cls.prior_dir / 'gcp25_inv1.nc'
        with netcdf_file(str(cls.prior), mode='w', version=2) as nc:
            nc.createDimension('time', 348)
            nc.createDimension('lat', 180)
            nc.createDimension('lon', 360)
            time=nc.createVariable('time','i',('time',))
            time.units=b'days since 1998-01-01 00:00:00'
            time.calendar=b'proleptic_gregorian'
            dates=pd.date_range('1998-01-01', periods=348, freq='MS')
            time[:]=np.asarray([(x-dates[0]).days for x in dates],dtype=np.int32)
            lat=nc.createVariable('lat','f',('lat',))
            lon=nc.createVariable('lon','f',('lon',))
            lat[:]=np.arange(-89.5,90,1,dtype=np.float32)
            lon[:]=np.arange(-179.5,180,1,dtype=np.float32)
            flux=nc.createVariable('flux_ch4_prior','f',('time','lat','lon'))
            flux.units=b'kg-CH4/m2/s'
            for y in range(348):
                flux[y,:,:]=np.float32(1e-13)

    @classmethod
    def tearDownClass(cls):
        cls.temp_all.cleanup()

    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.work=Path(self.temp.name)
        obj=object.__new__(PostFlux)
        obj.case='CYC'; obj.hcase='CYC'
        obj.root=self.work/'results2025'/'CYC'
        obj.diag_root=obj.root/'diagnostics'/'d5'
        obj.inv_dir=str(self.work/'inv_dir')+'/'
        obj.inv_lsc_dir=str(obj.root/'losscorr')+'/'
        obj.flx_apr_dir=str(self.prior_dir)+'/'
        obj.flx_apr_nc='gcp25_inv1.nc'
        obj.icase='s057'; obj.unpcases=['p30']; obj.unxcases=['ctl']; obj.invcases=['inv1']
        obj.yr_s=1999; obj.yr_e=2000; obj.ntime=24
        obj.executable=self.exe
        obj.source_code=ROOT/'fortran'/'df5_post_flux.f90'
        obj.build_fortran=lambda: None  # Test executable was compiled with gfortran above.
        obj.burden_source=ROOT/'fortran'/'df5_ch4_burloss.f90'
        obj.burden_executable=ROOT/'fortran'/'bin'/'df5_ch4_burloss'
        obj.val_obs_diff_threshold=100.0
        obj.val_obs_dir=str(self.work/'obs')+'/'
        obj.val_sts=str(self.work/'stations.csv')
        self.obj=obj
        actm = self.work / 'actm_prior'
        (actm / '1999').mkdir(parents=True)
        (actm / '1999' / 'z.gt3').write_bytes(b'Z')
        grz = self.work / 'grz'
        grz.write_bytes(b'G')
        obj.actm_prior_dir = str(actm)
        obj.d5_grz_file = str(grz)
        mask_dir=Path(obj.inv_dir)/'mask'
        mask_dir.mkdir(parents=True)
        mask=np.zeros((180,360),dtype='<f4')
        mask[90:,:]=1
        mask.tofile(mask_dir/'mask80.bin')
        np.full((180,360),1e-13,dtype='<f4').tofile(mask_dir/'ch4_regn_pulse.grd')
        self.p=obj.get_paths()
        self.p['source'].parent.mkdir(parents=True)
        self.p['burden'].parent.mkdir(parents=True)
        Path(obj.val_obs_dir).mkdir(parents=True)
        self.make_sources()
        self.make_burden()
        self.make_observations()

    def tearDown(self):
        self.temp.cleanup()

    def make_sources(self, value=1.0):
        with self.p['source'].open('w') as f:
            for r in range(1,55):
                f.write(f'land_{r:02d}\n24 , 2\n')
                for i in range(24):
                    year=1999+i//12; month=i%12+1
                    corr=value if r==1 and year==2000 else (5*value if r==1 else 0)
                    f.write(f'{year+(month-.5)/12:.6f} {corr:.9e} 0\n')
            f.write('anth\n')

    def make_burden(self, months=12, omit_year=None):
        with self.p['burden'].open('w') as f:
            f.write('year ch4_ref bch4 loh lcl lod n_months ref_month\n')
            for y in (1999,2000):
                if y != omit_year:
                    f.write(f'{y} 1800 5500 470 20 10 {months if y==2000 else 12} {months if y==2000 else 12}\n')

    def make_observations(self, observed_2000=1836, omit_year=None):
        pd.DataFrame({'site_id':['SYO'],'project':['surface-flask'],'f_name':['syo.txt']}).to_csv(self.obj.val_sts,index=False)
        with (Path(self.obj.val_obs_dir)/'syo.txt').open('w') as f:
            f.write('year\tmonth\tday\thour\tminute\tvalue\n')
            for y,val in ((1999,1818),(2000,observed_2000)):
                if y != omit_year:
                    f.write(f'{y}\t12\t15\t12\t0\t{val}\n')

    def test_full_integrated_run_noLC_and_LCprior(self):
        self.obj.run()
        self.assertTrue(self.p['nc'].exists())
        self.assertTrue(self.p['gt3'].exists())
        self.assertTrue(self.p['lc_nc'].exists())
        self.assertTrue(self.p['lc_gt3'].exists())
        self.assertTrue(self.p['lc_factor'].exists())
        self.assertTrue(self.p['lc_detail'].exists())
        self.assertEqual(self.p['gt3'].stat().st_size,24*33808)
        self.assertEqual(self.p['lc_gt3'].stat().st_size,24*33808)
        self.assertEqual(self.p['nc'].name,'s057_cyc_p30_ctl_inv1_noLC.nc')
        self.assertEqual(self.p['lc_nc'].name,'s057_cyc_p30_ctl_inv1_LCprior.nc')
        with xr.open_dataset(self.p['nc']) as ds_no, xr.open_dataset(self.p['lc_nc']) as ds_lc:
            x=ds_no.flux_ch4_post.values
            y=ds_lc.flux_ch4_post.values
            np.testing.assert_allclose(y[:12],x[:12]*1.01,rtol=4e-7,atol=1.e-20)
            np.testing.assert_allclose(y[12:],x[12:]*1.02,rtol=4e-7,atol=1.e-20)
            self.assertEqual(ds_no.attrs['loss_correction'],'NOT APPLIED')
            self.assertIn('SYO December obs / SPO PRIOR ACTM reference',ds_lc.attrs['loss_correction'])
        annual=pd.read_csv(self.p['lc_diag']/'annual_budget.csv')
        self.assertEqual(annual.year.tolist(),[1999,2000])
        np.testing.assert_allclose(annual.LC_fact,[1.01,1.02],rtol=1e-9)
        np.testing.assert_allclose(annual.LC_Tg_year/annual.noLC_Tg_year,[1.01,1.02],rtol=5e-7)
        lf=pd.read_csv(self.p['lc_factor'],sep='\t')
        self.assertEqual(lf.year.tolist(),[1999,2000])
        np.testing.assert_allclose(lf.LC_fact,[1.01,1.02],rtol=1e-9)
        budget=pd.read_csv(self.p['budget'])
        # Despite original 1999=5 Tg/y, 1999 correction must copy year 2000=1 Tg/y.
        self.assertAlmostEqual(budget.correction_Tg_month.iloc[0],31/365,places=6)
        self.assertFalse(any(self.p['nc'].parent.glob('*.grd')))

    def test_inca_additional_correction_full_period(self):
        self.obj.case = 'INCA'
        self.obj.yr_s, self.obj.yr_e = 1999, 2025
        years = np.arange(1999, 2026)
        monthly = pd.DataFrame([(y, m, 50.) for y in years for m in range(1, 13)], columns=['year', 'month', 'post_Tg_month'])
        factors = pd.Series(1.02, index=years)
        path = self.work / 'LC_fact_INCA.csv'
        table = self.obj.write_lc_table(monthly, factors, path)
        self.assertEqual(table.loc[2012, 'LC_fact_used'], 1.02)
        self.assertAlmostEqual(table.loc[2013, 'deltaAddLC'], 4.6462588962, places=9)
        self.assertEqual(list(pd.read_csv(path).columns), ['Year', 'noLC', 'withLC', 'withAddLC', 'deltaLC', 'deltaAddLC', 'LC_fact', 'LC_fact_used'])
        self.assertAlmostEqual(table.loc[2014, 'deltaAddLC'], 5.13533878, places=9)
        self.assertAlmostEqual(table.loc[2025, 'deltaAddLC'], 10.5152175018, places=9)
        np.testing.assert_allclose(table.LC_fact_used * 600., table.withAddLC, rtol=1.e-12)
        bad = pd.read_csv(path)
        bad.loc[bad.Year == 2021, 'LC_fact_used'] += 0.01
        bad.to_csv(path, index=False)
        with self.assertRaisesRegex(ValueError, 'LC_fact_used additional budget mismatch'):
            self.obj.read_lc_table(path)

    def test_inca_scaled_netcdf_and_gt3_end_to_end(self):
        self.obj.case = self.obj.hcase = 'INCA'
        self.obj.yr_s, self.obj.yr_e = 2014, 2015
        self.obj.root = self.work / 'results2025' / 'INCA'
        self.obj.diag_root = self.obj.root / 'diagnostics' / 'd5'
        self.obj.inv_lsc_dir = str(self.obj.root / 'losscorr') + '/'
        self.p = self.obj.get_paths()
        self.p['source'].parent.mkdir(parents=True)
        self.p['burden'].parent.mkdir(parents=True)
        with self.p['source'].open('w') as f:
            for r in range(1, 55):
                f.write(f'land_{r:02d}\n24 , 2\n')
                for i in range(24):
                    y, m = 2014 + i//12, i%12 + 1
                    f.write(f'{y+(m-.5)/12:.6f} {500. if r == 1 else 0.} 0\n')
        self.p['burden'].write_text('year ch4_ref bch4 loh lcl lod n_months ref_month\n2014 1800 5500 470 20 10 12 12\n2015 1800 5500 470 20 10 12 12\n')
        (Path(self.obj.val_obs_dir)/'syo.txt').write_text('year\tmonth\tday\thour\tminute\tvalue\n2014\t12\t15\t12\t0\t1818\n2015\t12\t15\t12\t0\t1836\n')
        self.obj.run()
        table = pd.read_csv(self.p['lc_table']).set_index('Year')
        annual = pd.read_csv(self.p['lc_diag'] / 'annual_budget.csv').set_index('year')
        self.assertEqual(self.p['lc_table'].name, 'LC_fact_INCA.csv')
        np.testing.assert_allclose(table.deltaAddLC, [5.13533878, 5.6244186638], rtol=0, atol=1.e-9)
        np.testing.assert_allclose(annual.LC_Tg_year, table.withAddLC, rtol=3.e-7)
        np.testing.assert_allclose(annual.GT3_Tg_year, annual.LC_Tg_year, rtol=3.e-7)
        with xr.open_dataset(self.p['nc']) as no, xr.open_dataset(self.p['lc_nc']) as lc:
            for year in (2014, 2015):
                np.testing.assert_allclose(lc.flux_ch4_post.sel(time=str(year)), no.flux_ch4_post.sel(time=str(year)) * table.loc[year, 'LC_fact_used'], rtol=4.e-7, atol=1.e-20)
        self.assertEqual(self.p['lc_gt3'].stat().st_size, 24 * 33808)

    def test_converter_failure_includes_fortran_log(self):
        # --- On Fortran failure, Python must show its actual error, not BrokenPipeError.
        failure = self.work / 'fail_converter.sh'
        failure.write_text('#!/bin/sh\necho D5_TEST_FORTRAN_FAIL >&2\nexit 7\n')
        failure.chmod(0o755)
        self.obj.executable = failure
        raw = self.work / 'posterior_float32.bin'
        raw.write_bytes(bytes(self.obj.ntime * 180 * 360 * 4))
        staged = {'raw': raw, 'config': self.work / 'post_config.nml'}
        logfile = self.work / 'converter.log'
        with self.assertRaisesRegex(RuntimeError, 'D5_TEST_FORTRAN_FAIL'):
            self.obj.convert_gt3(staged, logfile)
        self.assertIn('D5_TEST_FORTRAN_FAIL', logfile.read_text())

    def test_incomplete_year_is_error(self):
        self.make_burden(months=11)
        with self.assertRaisesRegex(ValueError,'Incomplete PRIOR burden years'):
            self.obj.run()
        self.assertFalse(self.p['lc_nc'].exists())
        self.assertFalse(self.p['nc'].exists())

    def test_empty_burden_is_rebuilt_automatically(self):
        # --- Reproduce the crash on moon03: stale zero-byte frt_burd_inv1.txt.
        self.p['burden'].write_bytes(b'')
        calls = []
        def regenerate(paths):
            calls.append(str(paths['burden']))
            self.make_burden()
        self.obj.build_burden_fortran = regenerate
        self.obj.run()
        self.assertEqual(calls, [str(self.p['burden'])])
        self.assertGreater(self.p['burden'].stat().st_size, 0)
        self.assertTrue(self.p['lc_gt3'].is_file())
        self.assertTrue(self.p['gt3'].is_file())

    def test_fortran_zero_output_reports_upstream_failure(self):
        self.p['burden'].write_bytes(b'')
        with mock.patch('d5_post.shutil.which', return_value='/opt/intel/bin/ifort'):
            with mock.patch('d5_post.subprocess.run'):
                with self.assertRaisesRegex(RuntimeError, 'finished without a nonempty output'):
                    self.obj.build_burden_fortran(self.p)
        self.assertFalse(self.p['burden'].exists())

    def test_missing_year_is_error(self):
        self.make_burden(omit_year=2000)
        with self.assertRaisesRegex(ValueError,'every inversion year'):
            self.obj.run()

    def test_missing_december_observation_is_error(self):
        self.make_observations(omit_year=2000)
        with self.assertRaisesRegex(ValueError,'Missing December SYO'):
            self.obj.run()

    def test_missing_year_coverage_columns_is_error(self):
        self.p['burden'].write_text('year ch4_ref bch4 loh lcl lod\n1999 1800 5500 470 20 10\n2000 1800 5500 470 20 10\n')
        before = self.p['burden'].read_bytes()
        with self.assertRaisesRegex(ValueError, 'Protected PRIOR burden has invalid columns'):
            self.obj.run()
        self.assertEqual(self.p['burden'].read_bytes(), before)

    def test_config_created_automatically_from_python(self):
        # --- Direct build is skipped when the burden is already cached.
        self.p['burden'].unlink()
        cfgdir = self.obj.root / 'config'
        self.assertFalse((cfgdir / 'd5_post.ini').exists())
        def simulate_run(*args, **kwargs):
            if Path(args[0][0]).name == 'df5_ch4_burloss':
                self.make_burden()
        with mock.patch('d5_post.shutil.which', return_value='/opt/intel/bin/ifort'):
            with mock.patch('d5_post.subprocess.run', side_effect=simulate_run) as runner:
                self.obj.build_burden_fortran(self.p)
        self.assertEqual(runner.call_count, 2)
        cfg = cfgdir / 'd5_post.ini'
        nml = cfgdir / 'd5_prior_burden.nml'
        self.assertTrue(cfg.is_file())
        self.assertTrue(nml.is_file())
        self.assertIn(self.obj.actm_prior_dir, cfg.read_text())
        self.assertIn(self.obj.d5_grz_file, cfg.read_text())
        self.assertIn(self.obj.actm_prior_dir, nml.read_text())
        self.assertIn(self.obj.d5_grz_file, nml.read_text())
        self.assertIn(str(self.p['burden']), nml.read_text())
        self.assertEqual(str(nml), str(runner.call_args_list[1].args[0][1]))

    def test_empty_ini_is_replaced_and_fortran_has_no_paths(self):
        cfgdir = self.obj.root / 'config'
        cfgdir.mkdir(parents=True, exist_ok=True)
        cfg = cfgdir / 'd5_post.ini'
        cfg.write_text('[prior]\nmodel_dir = \ngrz_file = \n')
        nml = self.obj.write_burden_namelist(self.p)
        self.assertIn(self.obj.actm_prior_dir, cfg.read_text())
        self.assertIn(self.obj.d5_grz_file, cfg.read_text())
        self.assertIn(self.obj.actm_prior_dir, nml.read_text())
        source = (ROOT / 'fortran' / 'df5_ch4_burloss.f90').read_text()
        self.assertNotIn('/S/', source)
        self.assertNotIn('../trout_MIROC/', source)
        self.assertNotIn('../results2025/', source)

    def test_missing_prior_year_is_error_not_skip(self):
        model = self.work / 'no_first_year'
        model.mkdir()
        self.obj.actm_prior_dir = str(model)
        with self.assertRaisesRegex(FileNotFoundError, 'first-year input missing'):
            self.obj.write_burden_namelist(self.p)

    def test_missing_grz_is_reported_with_path(self):
        self.obj.d5_grz_file = str(self.work / 'no-grz')
        with self.assertRaisesRegex(FileNotFoundError,'D5 GRZ not found'):
            self.obj.write_burden_namelist(self.p)

    def test_config_change_does_not_rebuild_existing_burden(self):
        cfg = self.obj.root / 'config' / 'd5_post.ini'
        cfg.parent.mkdir(parents=True, exist_ok=True)
        cfg.write_text('[prior]\nmodel_dir = /wrong/previous/path\ngrz_file = /wrong/grz\n')
        before = self.p['burden'].read_bytes()
        self.obj.build_burden_fortran = lambda paths: self.fail('Should NOT build burden from GT3')
        df = self.obj.read_prior_burden(self.p)
        self.assertEqual(len(df), 2)
        self.assertEqual(self.p['burden'].read_bytes(), before)
        self.assertIn('/wrong/previous/path', cfg.read_text())

    def test_config_does_not_rewrite_when_unchanged(self):
        cfg, _, _ = self.obj.read_burden_config(self.p)
        before = cfg.stat().st_mtime_ns
        cfg2, _, _ = self.obj.read_burden_config(self.p)
        self.assertEqual(cfg2.stat().st_mtime_ns, before)

    def test_environment_can_override_python_paths(self):
        model = self.work / 'override_actm'
        (model / '1999').mkdir(parents=True)
        (model / '1999' / 'z.gt3').write_bytes(b'Z')
        grz = self.work / 'override_grz'
        grz.write_bytes(b'G')
        with mock.patch.dict(os.environ, {'CH4_PRIOR_MODEL_DIR': str(model), 'CH4_GRZ_FILE': str(grz)}):
            ini, m, g = self.obj.read_burden_config(self.p)
        self.assertEqual(m, model)
        self.assertEqual(g, grz)
        self.assertIn(str(model), ini.read_text())
        self.assertIn(str(grz), ini.read_text())

    def test_syo_station_observations_only(self):
        # --- Confirm that SPO observations cannot enter the SYO LC calculation.
        station = pd.read_csv(self.obj.val_sts)
        other = station.copy()
        other['site_id'] = 'SPO'
        other['f_name'] = 'spo.txt'
        pd.concat([other, station], ignore_index=True).to_csv(self.obj.val_sts, index=False)
        (Path(self.obj.val_obs_dir) / 'spo.txt').write_text(
            'year\tmonth\tday\thour\tminute\tvalue\n'
            '1999\t12\t15\t12\t0\t1000\n'
            '2000\t12\t15\t12\t0\t1000\n'
        )
        values = self.obj.read_syo_obs()
        np.testing.assert_allclose(values, [1818, 1836])
        self.assertEqual(self.p['lc_factor'].name, 'gcp_LC_prior_SYO_inv1.txt')
        self.assertEqual(self.p['lc_detail'].name, 'gcp_burd_add_prior_SYO_inv1.txt')

    def test_syo_does_not_reuse_protected_spo_factors(self):
        # --- Old factor and diagnostic files stay untouched; SYO writes new names.
        old_factor = self.p['burden'].parent / 'gcp_LC_prior_inv1.txt'
        old_detail = self.p['burden'].parent / 'gcp_burd_add_prior_inv1.txt'
        old_factor.write_text('year\tLC_fact\n1999\t0.90\n2000\t0.90\n')
        old_detail.write_text('year\tLC_fact\n1999\t0.90\n2000\t0.90\n')
        snapshot = (old_factor.read_bytes(), old_detail.read_bytes())
        self.obj.build_burden_fortran = lambda paths: self.fail('Cached burden must not be recalculated')
        factors = self.obj.calculate_prior_lc(self.p)
        np.testing.assert_allclose(factors.to_numpy(), [1.01, 1.02])
        self.assertEqual(old_factor.read_bytes(), snapshot[0])
        self.assertEqual(old_detail.read_bytes(), snapshot[1])
        self.assertTrue(self.p['lc_factor'].exists())
        self.assertTrue(self.p['lc_detail'].exists())

    def test_inca_file_names(self):
        self.obj.case = 'INCA'
        self.obj.hcase = 'INCA'
        self.obj.root = self.work / 'results2025' / 'INCA'
        self.obj.diag_root = self.obj.root / 'diagnostics' / 'd5'
        self.obj.inv_lsc_dir = str(self.obj.root / 'losscorr') + '/'
        paths = self.obj.get_paths()
        self.assertEqual(paths['nc'].name, 's057_inca_p30_ctl_inv1_noLC.nc')
        self.assertEqual(paths['lc_nc'].name, 's057_inca_p30_ctl_inv1_LCprior.nc')
        self.assertEqual(paths['lc_gt3'].name, 's057_inca_p30_ctl_inv1_LCprior.gt3')

    def test_truncated_inversion_period_is_error(self):
        self.obj.ntime=23
        with self.assertRaisesRegex(ValueError,'12 complete months'):
            self.obj.run()

    def test_cached_three_files_are_untouched_on_second_run(self):
        self.obj.run()
        keys = ('burden', 'lc_factor', 'lc_detail')
        originals = {key: (self.p[key].read_bytes(), self.p[key].stat().st_mtime_ns)
                     for key in keys}
        # --- Cached files must be reused even if source directory disappears.
        (Path(self.obj.actm_prior_dir) / '1999' / 'z.gt3').unlink()
        self.make_observations(observed_2000=1872)  # Would give 1.04, previously 1.02.
        self.obj.build_burden_fortran = lambda paths: self.fail('Should NOT build burden from GT3')
        from contextlib import redirect_stdout
        from io import StringIO
        output = StringIO()
        with redirect_stdout(output):
            self.obj.run()
        logs = output.getvalue()
        self.assertIn('SKIP burden calculation from GT3', logs)
        self.assertIn('SKIP existing LC factors', logs)
        self.assertIn('SKIP existing burden/loss diagnostics', logs)
        for key in keys:
            data, mtime = originals[key]
            self.assertEqual(self.p[key].read_bytes(), data)
            self.assertEqual(self.p[key].stat().st_mtime_ns, mtime)
        with xr.open_dataset(self.p['nc']) as ds_no, xr.open_dataset(self.p['lc_nc']) as ds_lc:
            np.testing.assert_allclose(ds_lc.flux_ch4_post.isel(time=14).values,
                                       ds_no.flux_ch4_post.isel(time=14).values * 1.02,
                                       rtol=4e-7, atol=1e-20)

    def test_missing_lc_factor_restored_from_existing_diagnostics(self):
        self.obj.run()
        original_burden = self.p['burden'].read_bytes()
        original_detail = self.p['lc_detail'].read_bytes()
        self.p['lc_factor'].unlink()
        self.obj.build_burden_fortran = lambda paths: self.fail('Should NOT build burden from GT3')
        self.obj.calculate_prior_lc(self.p)
        df = pd.read_csv(self.p['lc_factor'], sep=r'\s+')
        np.testing.assert_allclose(df.LC_fact, [1.01, 1.02], rtol=0, atol=1e-8)
        self.assertEqual(self.p['lc_detail'].read_bytes(), original_detail)
        self.assertEqual(self.p['burden'].read_bytes(), original_burden)

    def test_existing_burden_and_factor_only_create_missing_diagnostics(self):
        self.obj.run()
        previous_burden = self.p['burden'].read_bytes()
        previous_factor = self.p['lc_factor'].read_bytes()
        self.p['lc_detail'].unlink()
        self.obj.build_burden_fortran = lambda paths: self.fail('Should NOT build burden from GT3')
        self.obj.calculate_prior_lc(self.p)
        self.assertTrue(self.p['lc_detail'].is_file())
        self.assertEqual(self.p['lc_factor'].read_bytes(), previous_factor)
        self.assertEqual(self.p['burden'].read_bytes(), previous_burden)

    def test_mismatched_existing_factor_and_detail_is_error(self):
        self.obj.run()
        tab = pd.read_csv(self.p['lc_factor'], sep=r'\s+')
        tab.loc[0, 'LC_fact'] = 1.23
        tab.to_csv(self.p['lc_factor'], sep='\t', index=False)
        old_factor = self.p['lc_factor'].read_bytes()
        with self.assertRaisesRegex(ValueError, 'Existing LC factors and diagnostics disagree'):
            self.obj.calculate_prior_lc(self.p)
        self.assertEqual(self.p['lc_factor'].read_bytes(), old_factor)


if __name__ == '__main__':
    unittest.main(verbosity=2)
