# -*- coding: utf-8 -*-
"""D5: posterior CH4 from D1 NetCDF + D4 TDI, plus PRIOR-derived LC.

Inputs:
    fluxes/gcp2025_flux_prior/gcp25_inv1.nc (348 months, 1998-2026)
    results2025/<CASE>/s057_p30/s057_ctl_inv1/predicted.sources
    inv_dir/mask/mask80.bin and ch4_regn_pulse.grd
Outputs:
    results2025/<CASE>/flux2d/s057_<case>_p30_ctl_inv1_noLC.nc
    results2025/<CASE>/flux2d/s057_<case>_p30_ctl_inv1_noLC.gt3
    results2025/<CASE>/flux2d/s057_<case>_p30_ctl_inv1_LCprior.nc
    results2025/<CASE>/flux2d/s057_<case>_p30_ctl_inv1_LCprior.gt3
    results2025/<CASE>/diagnostics/d5/p30_ctl_inv1_noLC/

No prior/posterior GRD is created. A Fortran process receives monthly posterior
fields from a temporary float32 binary file and performs the conservative
1-degree -> T42 GT3 conversion.
PRIOR LC uses annual burden/loss from the PRIOR ACTM and December SYO observations.
The cached ACTM reference ch4_ref remains the SPO grid point (not SYO).
Every inversion year must contain all 12 months. No fallback factors.
The case-specific LC_fact_<CASE>.csv is generated from the actual noLC budget.
Only LC_fact_used is applied to posterior fields; Fortran remaps them without LC.
"""
import argparse
import calendar
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.io import netcdf_file
from scipy.optimize import least_squares

from _set_case import SetCase


# ============================================================
# === D5: posterior flux assembly
class PostFlux(SetCase):

    def __init__(self, case=None):
        super().__init__()
        if case is not None and self.hcase != str(case).upper():
            raise ValueError('Case mismatch: ' + self.hcase + ' != ' + str(case))
        self.case = self.hcase
        self.root = Path(self.inv_wrk_dir).resolve()
        self.diag_root = self.root / 'diagnostics' / 'd5'
        self.source_code = Path(__file__).resolve().parent / 'fortran' / 'df5_post_flux.f90'
        override = os.environ.get('CH4_EXE_POST', '').strip()
        default = Path(self.fort_exe_dir) / 'df5_post_flux'
        self.executable = Path(override or default).expanduser().resolve()
        self.burden_source = self.source_code.parent / 'df5_ch4_burloss.f90'
        self.burden_executable = Path(self.fort_exe_dir) / 'df5_ch4_burloss'

    # --------------------------------------------------------
    # --- All existing project paths, no old stage_impl or prior GRD
    def get_paths(self, prior='p30', unc='ctl', model='inv1'):
        if prior not in self.unpcases or unc not in self.unxcases or model not in self.invcases:
            raise ValueError('Invalid D5 experiment: ' + str((prior, unc, model)))
        run = self.root / (self.icase + '_' + prior) / (self.icase + '_' + unc + '_' + model)
        stem = self.icase + '_' + self.case.lower() + '_' + prior + '_' + unc + '_' + model + '_noLC'
        out = self.root / 'flux2d'
        diag = self.diag_root / (prior + '_' + unc + '_' + model + '_noLC')
        stem_lc = self.icase + '_' + self.case.lower() + '_' + prior + '_' + unc + '_' + model + '_LCprior'
        lc_dir = Path(self.inv_lsc_dir).resolve()
        lc_diag = self.diag_root / (prior + '_' + unc + '_' + model + '_LCprior')
        lc_table_dir = lc_dir if (prior, unc, model) == ('p30', 'ctl', 'inv1') else lc_dir / (self.icase + '_' + prior + '_' + unc + '_' + model)
        return {
            'source': run / 'predicted.sources',
            'prior': Path(self.flx_apr_dir).resolve() / self.flx_apr_nc,
            'mask': Path(self.inv_dir).resolve() / 'mask' / 'mask80.bin',
            'basis': Path(self.inv_dir).resolve() / 'mask' / 'ch4_regn_pulse.grd',
            'nc': out / (stem + '.nc'),
            'gt3': out / (stem + '.gt3'),
            'diag': diag,
            'budget': diag / 'monthly_budget.csv',
            'regional': diag / 'regional_budget.csv',
            'lc_nc': out / (stem_lc + '.nc'),
            'lc_gt3': out / (stem_lc + '.gt3'),
            'lc_diag': lc_diag,
            'lc_table': lc_table_dir / ('LC_fact_' + self.case + '.csv'),
            'burden': lc_dir / ('frt_burd_' + model + '.txt'),
            'lc_factor': lc_dir / ('gcp_LC_prior_SYO_' + model + '.txt'),
            'lc_detail': lc_dir / ('gcp_burd_add_prior_SYO_' + model + '.txt'),
        }

    @staticmethod
    def check_file(filename):
        path = Path(filename)
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError('D5 input missing/empty: ' + str(path))
        if path.is_symlink():
            raise ValueError('D5 input cannot be a symlink: ' + str(path))

    # --------------------------------------------------------
    # --- Read D4 TDI native coefficients (Tg CH4 per 365-day year)
    def read_sources(self, filename):
        tdi = np.empty((self.ntime, 54), dtype=np.float64)
        with Path(filename).open('r', encoding='ascii', errors='replace') as f:
            for r in range(54):
                label = f.readline().strip()
                if label != 'land_' + format(r + 1, '02d'):
                    raise ValueError('Invalid D4 region label: ' + repr(label))
                header = f.readline()
                if not header:
                    raise ValueError('Truncated D4 header: region ' + str(r + 1))
                for m in range(self.ntime):
                    row = f.readline().replace(',', ' ').split()
                    if len(row) < 2:
                        raise ValueError('Truncated D4 month: ' + str((r + 1, m + 1)))
                    stamp = float(row[0].replace('D', 'E').replace('d', 'e'))
                    value = float(row[1].replace('D', 'E').replace('d', 'e'))
                    year, month = self.yr_s + m // 12, m % 12 + 1
                    expect = year + (month - 0.5) / 12
                    if abs(stamp - expect) > 0.001:
                        raise ValueError('D4 calendar mismatch: region ' + str(r + 1) +
                                         ', expected ' + str((year, month)))
                    if not np.isfinite(value):
                        raise ValueError('Nonfinite TDI regional coefficient')
                    tdi[m, r] = value
            # --- Legacy D5 and D4 diagnostics consume exactly 54 land regions.
            #     TDI may append further records; they are not regional corrections.
            trailing = [line.strip() for line in f if line.strip()]
            if trailing:
                print('D5 TDI: ignored', len(trailing),
                      'trailing nonblank records after land_54; first:', repr(trailing[0][:120]))
        if np.max(np.abs(tdi)) < 1.0e-12:
            raise ValueError('ZERO predicted.sources: refusing posterior output')
        # --- Use the 2000 monthly regional corrections for January-December 1999
        if self.yr_s == 1999 and self.ntime >= 24:
            tdi[:12, :] = tdi[12:24, :]
            print('D5 CORR 1999 = CORR 2000 (monthly, all 54 regions)')
        return tdi

    # --------------------------------------------------------
    # --- Read record 1 of legacy direct-access Fortran files.
    #     The original df5_ch4_grd.f90 uses READ(unit, REC=1), regardless
    #     of how many complete grid records the file contains.
    @staticmethod
    def read_direct_grid(filename):
        path = Path(filename)
        cells = 360 * 180
        record_bytes = cells * np.dtype('<f4').itemsize
        size = path.stat().st_size
        if size < record_bytes or size % record_bytes:
            raise ValueError('Invalid Fortran direct-access grid: ' + str(path) +
                             '; size=' + str(size) + ' bytes, expected a whole number of ' +
                             str(record_bytes) + '-byte records (360x180 float32).')
        with path.open('rb') as file:
            grid = np.fromfile(file, dtype='<f4', count=cells)
        if grid.size != cells:
            raise ValueError('Short first grid record: ' + str(path))
        print('D5 input grid:', path.name, '| bytes:', size,
              '| 1-degree records:', size // record_bytes, '| selected: 1')
        return grid.reshape(180, 360).astype(np.float64)

    # --------------------------------------------------------
    # --- Decode original direct-access mask and land basis, not GRD prior.
    def read_regions(self, paths, tdi):
        mask = self.read_direct_grid(paths['mask'])
        basis = self.read_direct_grid(paths['basis'])
        if not np.isfinite(mask).all() or not np.isfinite(basis).all():
            raise ValueError('Invalid mask or basis: NaN/Inf')
        if (basis < 0).any():
            raise ValueError('Negative regional pulse basis')
        index = np.rint(mask).astype(np.int16)
        valid = (index >= 1) & (index <= 54) & (np.abs(index - mask) < 0.01)
        if not np.any(valid):
            raise ValueError('Mask contains no recognized regions')
        # --- Match original df5_ch4_grd.f90: only 1..54 are inverted land regions.
        #     mask80.bin may contain other (e.g., 55..80) region IDs: leave their
        #     prior flux unchanged, just as the legacy Fortran does.
        ignored = (~valid) & (np.abs(mask) > 0.01)
        if np.any(ignored):
            values, counts_ignored = np.unique(mask[ignored], return_counts=True)
            order = np.argsort(counts_ignored)[::-1][:8]
            summary = ', '.join(str(float(values[i])) + ':' + str(int(counts_ignored[i])) for i in order)
            print('D5 regional mask: ignored', int(np.count_nonzero(ignored)),
                  'cells outside regions 1..54; most common values:', summary)
        region = np.where(valid, index, 0)
        lat_edges = np.deg2rad(np.arange(-90, 91, dtype=np.float64))
        area_lat = 6371000.0**2 * (2 * np.pi / 360) * np.diff(np.sin(lat_edges))
        area = area_lat[:, None]
        mass_year = basis * area * 365 * 86400 * 1.0e-9
        total = np.bincount(region.ravel(), weights=mass_year.ravel(), minlength=55)
        counts = np.bincount(region.ravel(), minlength=55)
        for r in range(1, 55):
            if total[r] <= 0 and np.max(np.abs(tdi[:, r - 1])) > 1.e-12:
                raise ValueError('Missing basis for nonzero TDI region ' + str(r))
        print('D5 regional mask cells:', int(np.sum(valid)), 'unassigned:', int(np.sum(~valid)))
        return region, basis, area_lat, total, counts

    # --------------------------------------------------------
    # --- Verify D1 coordinates + time before streaming any data to Fortran
    def check_prior_nc(self, ds):
        var = ds.get('flux_ch4_prior')
        if var is None or var.dims != ('time', 'lat', 'lon'):
            raise ValueError('D1 NetCDF must contain flux_ch4_prior(time,lat,lon)')
        if var.attrs.get('units') not in ('kg-CH4/m2/s', 'kg CH4 m-2 s-1', 'kg CH4/m2/s'):
            raise ValueError('Unexpected D1 prior units: ' + str(var.attrs.get('units')))
        if var.shape != (348, 180, 360):
            raise ValueError('Expected D1 prior shape (348,180,360), got ' + str(var.shape))
        expect_time = pd.date_range('1998-01-01', '2026-12-01', freq='MS')
        dates = pd.to_datetime(ds.time.values)
        if not np.array_equal(dates.values, expect_time.values):
            raise ValueError('D1 NetCDF has wrong monthly calendar; expected 1998-2026')
        lat = np.asarray(ds.lat.values, dtype=np.float64)
        lon = np.asarray(ds.lon.values, dtype=np.float64)
        ilat = np.argsort(lat)
        ilon = np.argsort((lon + 180) % 360 - 180)
        normlon = (lon[ilon] + 180) % 360 - 180
        if not np.allclose(lat[ilat], np.arange(-89.5, 90, 1), atol=1.e-4, rtol=0):
            raise ValueError('D1 prior latitude centers are not standard 1-degree grid')
        if not np.allclose(normlon, np.arange(-179.5, 180, 1), atol=1.e-4, rtol=0):
            raise ValueError('D1 prior longitude centers are not standard 1-degree grid')
        if (self.yr_s, self.yr_e, self.ntime) != (1999, 2025, 324):
            # Tests may override the period, but the input calendar must still be complete.
            if self.ntime < 1 or self.yr_s < 1998 or self.yr_s > 2026:
                raise ValueError('Invalid D5 interval')
        return ilat, ilon

    # --------------------------------------------------------
    # --- Compile only the Fortran 1-degree to T42 stream converter
    def build_fortran(self):
        if not self.source_code.is_file():
            raise FileNotFoundError('Missing D5 Fortran: ' + str(self.source_code))
        if os.environ.get('CH4_EXE_POST', '').strip():
            self.check_file(self.executable)
            return
        compiler = 'ifort'
        stamp = self.executable.with_name(self.executable.name + '.build_hash')
        digest = hashlib.sha256(self.source_code.read_bytes() + b'|ifort -O2 -free -module|').hexdigest()
        if self.executable.is_file() and stamp.is_file() and stamp.read_text().strip() == digest:
            return
        if not shutil.which(compiler):
            raise RuntimeError('Fortran compiler unavailable: ' + compiler)
        flags = ['-O2', '-free', '-module', str(self.source_code.parent)]
        self.executable.parent.mkdir(parents=True, exist_ok=True)
        cmd = [compiler] + flags + ['-o', str(self.executable), str(self.source_code)]
        print('D5 build:', ' '.join(cmd))
        subprocess.run(cmd, check=True, cwd=str(self.executable.parent))
        stamp.write_text(digest + '\n', encoding='ascii')

    # --------------------------------------------------------
    # --- Output NetCDF3 compatible with D1; no prior GRD anywhere
    def write_nc_header(self, outfile):
        nc = netcdf_file(str(outfile), mode='w', version=2)
        nc.createDimension('time', self.ntime)
        nc.createDimension('lat', 180)
        nc.createDimension('lon', 360)
        tim = nc.createVariable('time', 'i', ('time',))
        tim.units = ('days since ' + str(self.yr_s) + '-01-01 00:00:00').encode('ascii')
        tim.calendar = b'proleptic_gregorian'
        dates = pd.date_range(str(self.yr_s) + '-01-01', periods=self.ntime, freq='MS')
        tim[:] = np.array([(day - dates[0]).days for day in dates], dtype=np.int32)
        lat = nc.createVariable('lat', 'f', ('lat',))
        lon = nc.createVariable('lon', 'f', ('lon',))
        lat.units, lon.units = b'degrees_north', b'degrees_east'
        lat[:] = np.arange(-89.5, 90, 1, dtype=np.float32)
        lon[:] = np.arange(-179.5, 180, 1, dtype=np.float32)
        flux = nc.createVariable('flux_ch4_post', 'f', ('time', 'lat', 'lon'))
        flux.units = b'kg-CH4/m2/s'
        flux.long_name = b'CH4 posterior emissions without loss correction'
        nc.source_prior = b'gcp25_inv1.nc'
        nc.source_inversion = b'D4 predicted.sources (54 regional series)'
        nc.loss_correction = b'NOT APPLIED'
        nc.inversion_case = self.case.encode('ascii')
        return nc, flux

    @staticmethod
    def quote(value):
        value = str(value)
        if "'" in value or '\n' in value or '\r' in value or len(value) > 1024:
            raise ValueError('Invalid Fortran namelist path')
        return "'" + value + "'"

    def write_config(self, paths, staged):
        contents = [
            '&post_config',
            ' out_gt3 = ' + self.quote(staged['gt3']),
            ' budget_file = ' + self.quote(staged['gt3_budget']),
            ' input_flux = ' + self.quote(staged['raw']),
            ' initial_year = ' + str(self.yr_s),
            ' nmonths = ' + str(self.ntime),
            '/',
        ]
        staged['config'].write_text('\n'.join(contents) + '\n', encoding='ascii')

    # --------------------------------------------------------
    # --- Every inversion calendar year must have exactly January-December.
    def check_full_years(self):
        if self.yr_e < self.yr_s or self.ntime != 12 * (self.yr_e - self.yr_s + 1):
            raise ValueError('D5 requires 12 complete months for every inversion year')

    # --------------------------------------------------------
    # --- Generate BOTH case-specific configs from Python project paths.
    #     Fortran receives all filenames through the generated namelist.
    def read_burden_config(self, paths):
        config_dir = self.root / 'config'
        config_dir.mkdir(parents=True, exist_ok=True)
        filename = config_dir / 'd5_post.ini'

        # --- PRIOR ACTM: use the same input as D3 for this CYC/INCA case.
        model_dir = os.environ.get('CH4_PRIOR_MODEL_DIR', '').strip()
        if not model_dir:
            for attr in ('actm_prior_dir', 'f2_model_dir', 'inv_mod_dir'):
                value = getattr(self, attr, None)
                if value:
                    model_dir = str(value)
                    break
        if not model_dir:
            # --- Support older _set_case.py versions without f2_model_dir.
            model_names = {
                'CYC': 'CH4_t42l67_CYC_apr_H_261103',
                'INCA': 'CH4_t42l67_INCA_apr_H_261104',
            }
            model_dir = str(self.root.parent.parent / 'trout_MIROC' / model_names[self.case])

        # --- GRZ was previously hardcoded inside df5_ch4_burloss.f90.
        #     The default now lives ONLY in Python (optional CH4_GRZ_FILE override).
        grz_file = os.environ.get('CH4_GRZ_FILE', '').strip()
        if not grz_file:
            grz_file = str(getattr(self, 'd5_grz_file', '') or
                           getattr(self, 'grz_file', '') or
                           '/S/home01/G5070/y0715/MIROC4.0/data/a_data/t42/grz')

        code_root = Path(__file__).resolve().parent
        model_dir = Path(model_dir).expanduser()
        grz_file = Path(grz_file).expanduser()
        if not model_dir.is_absolute():
            model_dir = code_root / model_dir
        if not grz_file.is_absolute():
            grz_file = code_root / grz_file
        model_dir = model_dir.resolve()
        grz_file = grz_file.resolve()

        # --- Refresh old/empty INIs automatically, but avoid needless mtime changes.
        content = '[prior]\nmodel_dir = ' + str(model_dir) + '\ngrz_file = ' + str(grz_file) + '\n'
        if not filename.is_file() or filename.read_text(encoding='utf-8') != content:
            filename.write_text(content, encoding='utf-8')
            print('D5 generated PRIOR path config:', filename)

        if not model_dir.is_dir():
            raise FileNotFoundError('D5 PRIOR ACTM directory not found: ' + str(model_dir))
        year_file = model_dir / str(self.yr_s) / 'z.gt3'
        if not year_file.is_file():
            raise FileNotFoundError('D5 PRIOR first-year input missing: ' + str(year_file) +
                                    ' (check _set_case.py PRIOR ACTM directory)')
        if not grz_file.is_file():
            raise FileNotFoundError('D5 GRZ not found: ' + str(grz_file) +
                                    ' (set CH4_GRZ_FILE or d5_grz_file in _set_case.py)')
        return filename, model_dir, grz_file

    def write_burden_namelist(self, paths):
        ini_file, model_dir, grz_file = self.read_burden_config(paths)
        nml_file = ini_file.parent / 'd5_prior_burden.nml'
        nml_file.write_text('\n'.join([
            '&burden_config',
            ' prior_model_dir = ' + self.quote(model_dir),
            ' grz_file = ' + self.quote(grz_file),
            ' output_file = ' + self.quote(paths['burden']),
            '/',
        ]) + '\n', encoding='ascii')
        return nml_file

    # --------------------------------------------------------
    # --- Recalculate the PRIOR ACTM burden/loss, with Python-resolved paths.
    def build_burden_fortran(self, paths):
        if paths['burden'].is_file() and paths['burden'].stat().st_size > 0:
            print('D5 LC PRIOR: SKIP existing burden (no GT3 calculation):', paths['burden'])
            return
        if not self.burden_source.is_file():
            raise FileNotFoundError('Missing PRIOR burden Fortran: ' + str(self.burden_source))
        namelist_file = self.write_burden_namelist(paths)
        compiler = 'ifort'
        if not shutil.which(compiler):
            raise RuntimeError('Fortran compiler unavailable: ' + compiler)
        self.burden_executable.parent.mkdir(parents=True, exist_ok=True)
        flags = ['-O2', '-free', '-module', str(self.burden_source.parent)]
        cmd = [compiler] + flags + ['-o', str(self.burden_executable), str(self.burden_source)]
        print('D5 PRIOR burden build:', ' '.join(cmd))
        subprocess.run(cmd, check=True, cwd=str(self.burden_source.parent))
        paths['burden'].parent.mkdir(parents=True, exist_ok=True)
        # --- An aborted previous Fortran run may have left an empty output.
        #     Remove it before rebuilding; an empty table is never a valid cache.
        if paths['burden'].is_file() and paths['burden'].stat().st_size == 0:
            print('D5 PRIOR burden: removing empty file from failed run:', paths['burden'])
            paths['burden'].unlink()
        print('D5 PRIOR burden config:', namelist_file)
        print('D5 calculating PRIOR burden and chemical loss')
        subprocess.run([str(self.burden_executable), str(namelist_file)], check=True,
                       cwd=str(Path(__file__).resolve().parent))
        if not paths['burden'].is_file() or paths['burden'].stat().st_size == 0:
            raise RuntimeError('D5 PRIOR burden Fortran finished without a nonempty output: ' +
                               str(paths['burden']) + '. Check the Fortran messages above '
                               'and the GT3 files in the configured PRIOR ACTM directory.')

    # --------------------------------------------------------
    # --- Annual PRIOR burden/loss; missing or partial year is an ERROR.
    def read_prior_burden(self, paths):
        if paths['burden'].is_file() and paths['burden'].stat().st_size > 0:
            print('D5 LC PRIOR: SKIP burden calculation from GT3 (existing file):', paths['burden'])
        else:
            print('D5 LC PRIOR: burden missing/empty; calculating from PRIOR ACTM GT3:', paths['burden'])
            self.build_burden_fortran(paths)
        self.check_file(paths['burden'])
        df = pd.read_csv(paths['burden'], sep=r'\s+')
        cols = ['year', 'ch4_ref', 'bch4', 'loh', 'lcl', 'lod', 'n_months', 'ref_month']
        if not set(cols).issubset(df.columns):
            raise ValueError('Protected PRIOR burden has invalid columns (no overwrite): ' + str(paths['burden']))
        df = df[cols].apply(pd.to_numeric, errors='raise')
        if df.isna().any().any() or not np.isfinite(df.to_numpy(dtype=float)).all():
            raise ValueError('Invalid PRIOR burden/loss: NaN or Inf')
        expected = pd.Index(range(self.yr_s, self.yr_e + 1), name='year')
        if df['year'].duplicated().any() or not np.array_equal(df['year'].to_numpy(), expected.to_numpy()):
            raise ValueError('PRIOR burden must contain every inversion year exactly once: ' + str(list(expected)))
        if (df['n_months'] != 12).any() or (df['ref_month'] != 12).any():
            bad = df.loc[(df.n_months != 12) | (df.ref_month != 12), 'year'].tolist()
            raise ValueError('Incomplete PRIOR burden years (12 months required): ' + str(bad))
        if (df[['ch4_ref', 'bch4']] <= 0).any().any() or (df[['loh', 'lcl', 'lod']] < 0).any().any():
            raise ValueError('Invalid PRIOR CH4 concentration, burden or sink')
        df = df.set_index('year')
        df['lch4'] = df[['loh', 'lcl', 'lod']].sum(axis=1)
        if (df['lch4'] <= 0).any():
            raise ValueError('PRIOR chemical loss must be positive')
        return df

    # --------------------------------------------------------
    # --- Read December SYO observations. The cached PRIOR ch4_ref is at SPO.
    def read_syo_obs(self):
        stations = pd.read_csv(self.val_sts)
        selected = stations['site_id'].astype(str).str.strip().eq('SYO')
        selected &= stations['project'].astype(str).str.contains('surface|tower', case=False, na=False)
        files = stations.loc[selected, 'f_name'].dropna().unique()
        if len(files) != 1:
            raise ValueError('Expected one SYO surface observation file in ' + str(self.val_sts))
        fname = Path(self.val_obs_dir) / str(files[0])
        self.check_file(fname)
        df = pd.read_csv(fname, sep='\t', usecols=['year', 'month', 'day', 'hour', 'minute', 'value'])
        df = df.apply(pd.to_numeric, errors='coerce').replace([np.inf, -np.inf], np.nan)
        valid = (df.year.between(self.yr_s, self.yr_e) & df.month.between(1, 12)
                 & df.day.between(1, 31) & df.hour.between(0, 23)
                 & df.minute.between(0, 59) & df.value.gt(0))
        df = df.loc[valid].copy()
        df['datetime'] = pd.to_datetime(df[['year', 'month', 'day', 'hour', 'minute']], errors='coerce')
        by_time = df.dropna(subset=['datetime']).groupby('datetime')['value'].mean()
        obs = by_time.groupby(by_time.index.to_period('M')).mean().rename('ch4_obs')
        if obs.empty:
            raise ValueError('Empty SYO observations: ' + str(fname))
        if len(obs) > 7:
            t = (obs.index.asi8.astype(float) - obs.index.asi8.mean()) / 120.0
            phase = 2.0 * np.pi * (obs.index.month - 1) / 12.0
            design = np.column_stack([np.ones(len(obs)), t, t**2, t**3,
                                      np.sin(phase), np.cos(phase)])
            initial, _, rank, _ = np.linalg.lstsq(design, obs.to_numpy(), rcond=None)
            if rank == design.shape[1] and len(obs) > rank:
                fit = least_squares(lambda a: design @ a - obs.to_numpy(), initial,
                                    loss='huber', f_scale=self.val_obs_diff_threshold)
                if not fit.success:
                    raise RuntimeError('SYO observation fit failed: ' + fit.message)
                bad = np.abs(obs.to_numpy() - design @ fit.x) > self.val_obs_diff_threshold
                print('D5 LC PRIOR: dropped SYO observation months:', int(bad.sum()))
                obs = obs.iloc[np.where(~bad)[0]]
        december = pd.PeriodIndex([f'{year:04d}-12' for year in range(self.yr_s, self.yr_e + 1)], freq='M')
        obs_dec = obs.reindex(december)
        if obs_dec.isna().any():
            missing = [int(y) for y, v in zip(range(self.yr_s, self.yr_e + 1), obs_dec.isna()) if v]
            raise ValueError('Missing December SYO observations for complete years: ' + str(missing))
        return obs_dec.to_numpy(dtype=float)

    # --------------------------------------------------------
    # --- Compute PRIOR LC coefficients + loss/burden diagnostics for all years.
    def calculate_prior_lc(self, paths):
        burden = self.read_prior_burden(paths)
        expected = pd.Index(range(self.yr_s, self.yr_e + 1), name='year')

        # --- Reuse existing coefficients; do not recalculate from observations.
        #     A file from a previous run is protected, not silently overwritten.
        saved = {}
        for key in ('lc_factor', 'lc_detail'):
            path = paths[key]
            if path.exists():
                self.check_file(path)
                saved[key] = pd.read_csv(path, sep=r'\s+')
                if not {'year', 'LC_fact'}.issubset(saved[key].columns):
                    raise ValueError('Protected LC file has invalid columns: ' + str(path))
                tab = saved[key]
                if (tab.year.duplicated().any() or
                        not np.array_equal(tab.year.to_numpy(), expected.to_numpy()) or
                        not np.isfinite(tab.LC_fact.to_numpy(dtype=float)).all() or
                        (tab.LC_fact <= 0).any()):
                    raise ValueError('Protected LC file has invalid/incomplete years: ' + str(path))
                saved[key] = tab.set_index('year')['LC_fact'].astype(float)
                print('D5 LC PRIOR: SKIP existing ' +
                      ('LC factors' if key == 'lc_factor' else 'burden/loss diagnostics') + ':', path)

        if 'lc_factor' in saved and 'lc_detail' in saved:
            if not np.allclose(saved['lc_factor'], saved['lc_detail'], rtol=0, atol=1e-8):
                raise ValueError('Existing LC factors and diagnostics disagree; files are protected')
            print('D5 LC PRIOR: using saved LC factors for', len(expected), 'complete years')
            return saved['lc_factor']

        # --- If only diagnostics exist, restore the missing small factor file
        #     directly from them. The expensive burden must not be rerun.
        if 'lc_detail' in saved and 'lc_factor' not in saved:
            factors = saved['lc_detail']
            paths['lc_factor'].parent.mkdir(parents=True, exist_ok=True)
            factors.rename('LC_fact').reset_index().to_csv(paths['lc_factor'], sep='\t',
                                    index=False, float_format='%.8f')
            print('D5 LC PRIOR: CREATED missing LC factors from existing diagnostics:', paths['lc_factor'])
            return factors

        # --- New diagnostics, computed using December SYO observations.
        obs = self.read_syo_obs()
        df = burden.copy()
        df['ch4_obs'] = obs
        df['d_ch4'] = df.ch4_ref - df.ch4_obs
        new_factors = df.ch4_obs / df.ch4_ref
        if not np.isfinite(new_factors.to_numpy()).all() or (new_factors <= 0).any():
            raise ValueError('Invalid PRIOR LC factor')
        if 'lc_factor' in saved:
            # --- Existing LC factors remain authoritative for flux generation.
            factors = saved['lc_factor']
            if not np.allclose(factors, new_factors, rtol=0, atol=1e-8):
                raise ValueError('Existing LC factors differ from current SYO observations; ' +
                                 'refusing to create inconsistent diagnostics or overwrite LC factors')
        else:
            factors = new_factors.rename('LC_fact')

        df['LC_fact'] = factors
        df['bch4_corr'] = df.bch4 * df.LC_fact
        df['d_bch4'] = df.bch4_corr - df.bch4
        df['lch4_corr'] = df.lch4 * df.LC_fact
        df['d_lch4'] = df.lch4_corr - df.lch4
        df['LC'] = -df.d_lch4
        df['d_bch4_dt'] = df.d_bch4.diff()
        df['d_emission_balance'] = df.d_bch4_dt + df.d_lch4
        paths['lc_factor'].parent.mkdir(parents=True, exist_ok=True)
        if 'lc_factor' not in saved:
            df[['LC_fact']].reset_index().to_csv(paths['lc_factor'], sep='\t',
                                 index=False, float_format='%.8f')
            print('D5 LC PRIOR: CREATED LC factors:', paths['lc_factor'])
        detail = ['ch4_obs', 'ch4_ref', 'd_ch4', 'bch4', 'bch4_corr', 'lch4',
                  'lch4_corr', 'LC', 'LC_fact', 'd_bch4', 'd_lch4', 'd_bch4_dt',
                  'd_emission_balance', 'n_months', 'ref_month']
        df[detail].reset_index().to_csv(paths['lc_detail'], sep='\t', index=False,
                                         float_format='%.8f', na_rep='NaN')
        print('D5 LC PRIOR: CREATED burden/loss diagnostics:', paths['lc_detail'])
        print('D5 LC PRIOR: burden/loss and SYO December matched for', len(df), 'complete years')
        return factors

    # --------------------------------------------------------
    # --- Convert a complete temporary float32 binary file to GT3.
    #     A regular file avoids ifort /dev/stdin pipes and exposes Fortran errors.
    def convert_gt3(self, staged, logfile):
        expected = self.ntime * 180 * 360 * 4
        actual = staged['raw'].stat().st_size
        if actual != expected:
            raise RuntimeError('D5 raw stream length mismatch: ' + str(actual) + ' != ' + str(expected))
        with Path(logfile).open('w', encoding='utf-8') as log:
            result = subprocess.run([str(self.executable), str(staged['config'])],
                                    stdout=log, stderr=subprocess.STDOUT,
                                    cwd=str(staged['raw'].parent), check=False)
        if result.returncode != 0:
            details = Path(logfile).read_text(encoding='utf-8', errors='replace').splitlines()[-25:]
            raise RuntimeError('D5 GT3 Fortran failed (exit=' + str(result.returncode) +
                               '): ' + str(logfile) + '\n' + '\n'.join(details))

    # --------------------------------------------------------
    # --- Additional emission correction agreed for INCA (Tg CH4/calendar year).
    #     2013-2025: linear extension of the previously selected correction.
    #     No additional correction for CYC or years outside this interval.
    def get_additional_lc(self, years):
        years = np.asarray(years, dtype=int)
        additional = np.zeros(len(years), dtype=np.float64)
        if self.case == 'INCA':
            mask = (years >= 2013) & (years <= 2025)
            lc_scale = 1.5
            additional[mask] = lc_scale * (4.6462588962 + (years[mask] - 2013) * 0.4890798838)
        elif self.case != 'CYC':
            raise ValueError('D5 unsupported LC case: ' + str(self.case))
        return additional

    # --------------------------------------------------------
    # --- Create case-specific annual LC table from actual noLC monthly masses.
    #     Keep original LC columns for diagnostics; only LC_fact_used is applied.
    def write_lc_table(self, budget, lc_factor, outfile):
        years = np.arange(self.yr_s, self.yr_e + 1, dtype=int)
        expected = [(y, m) for y in years for m in range(1, 13)]
        if list(budget[['year', 'month']].itertuples(index=False, name=None)) != expected:
            raise ValueError('D5 LC table requires all 12 months in every year')
        annual = budget.groupby('year', sort=True).post_Tg_month.sum().reindex(years)
        base = lc_factor.reindex(years).to_numpy(dtype=np.float64)
        mass = annual.to_numpy(dtype=np.float64)
        if not np.isfinite(mass).all() or (mass <= 0).any():
            raise ValueError('D5 LC invalid noLC annual masses')
        if not np.isfinite(base).all() or (base <= 0).any():
            raise ValueError('D5 LC invalid original annual factors')
        df = pd.DataFrame({'Year': years, 'noLC': mass})
        df['withLC'] = mass * base
        df['deltaLC'] = df.withLC - df.noLC
        df['LC_fact'] = base
        df['deltaAddLC'] = self.get_additional_lc(years)
        df['withAddLC'] = df.withLC + df.deltaAddLC
        df['LC_fact_used'] = df.LC_fact + df.deltaAddLC / df.noLC
        cols = ['Year', 'noLC', 'withLC', 'withAddLC', 'deltaLC', 'deltaAddLC', 'LC_fact', 'LC_fact_used']
        df[cols].to_csv(outfile, index=False, float_format='%.17g')
        print('D5 LC table: CREATED', outfile)
        return self.read_lc_table(outfile)

    # --------------------------------------------------------
    # --- Read the working CSV, not the legacy two-column factor table.
    def read_lc_table(self, filename):
        self.check_file(filename)
        df = pd.read_csv(filename, float_precision='round_trip')
        cols = ['Year', 'noLC', 'withLC', 'withAddLC', 'deltaLC', 'deltaAddLC', 'LC_fact', 'LC_fact_used']
        if list(df.columns) != cols:
            raise ValueError('D5 invalid LC CSV columns: ' + str(filename))
        for col in cols:
            df[col] = pd.to_numeric(df[col], errors='raise')
        if not np.array_equal(df.Year.to_numpy(), np.arange(self.yr_s, self.yr_e + 1)):
            raise ValueError('D5 invalid LC CSV year coverage: ' + str(filename))
        if not np.isfinite(df[cols].to_numpy()).all() or (df[['noLC', 'LC_fact', 'LC_fact_used']] <= 0).any().any():
            raise ValueError('D5 invalid LC CSV values: ' + str(filename))
        if not np.allclose(df.withLC, df.noLC * df.LC_fact, rtol=1.e-10, atol=1.e-9):
            raise ValueError('D5 LC original annual budget mismatch')
        if not np.allclose(df.deltaLC, df.withLC - df.noLC, rtol=1.e-10, atol=1.e-9):
            raise ValueError('D5 LC original delta mismatch')
        if not np.allclose(df.deltaAddLC, df.noLC * (df.LC_fact_used - df.LC_fact), rtol=1.e-10, atol=1.e-9):
            raise ValueError('D5 LC_fact_used additional budget mismatch')
        if not np.allclose(df.deltaAddLC, self.get_additional_lc(df.Year), rtol=0, atol=1.e-9):
            raise ValueError('D5 LC CSV does not match the configured case correction')
        if not np.allclose(df.withAddLC, df.withLC + df.deltaAddLC, rtol=1.e-10, atol=1.e-9):
            raise ValueError('D5 withAddLC budget mismatch')
        if not np.allclose(df.withAddLC, df.noLC * df.LC_fact_used, rtol=1.e-10, atol=1.e-9):
            raise ValueError('D5 LC_fact_used final budget mismatch')
        return df.set_index('Year')

    # --------------------------------------------------------
    # --- Print the same columns as the working LC CSV
    def print_lc_table(self, df):
        print('\n==============================================================')
        print('D5 Annual CH4 fluxes and Loss Correction')
        print('==============================================================')
        print('Year          : Calendar year')
        print('noLC          : Posterior flux without LC [Tg CH4/yr]')
        print('withLC        : Posterior flux with original LC [Tg CH4/yr]')
        print('withAddLC     : Posterior flux with original and additional LC [Tg CH4/yr]')
        print('deltaLC       : Original LC correction [Tg CH4/yr]')
        print('deltaAddLC    : Additional LC correction [Tg CH4/yr]')
        print('LC_fact       : Original LC scaling factor [dimensionless]')
        print('LC_fact_used  : Final LC scaling factor used for flux conversion [dimensionless]')
        print('==============================================================\n')
        print(f"{'Year':>4} {'noLC':>12} {'withLC':>12} {'withAddLC':>12} {'deltaLC':>12} {'deltaAddLC':>12} {'LC_fact':>12} {'LC_fact_used':>13}")
        for r in df.reset_index().itertuples(index=False):
            print(f'{int(r.Year):4d} {r.noLC:12.3f} {r.withLC:12.3f} {r.withAddLC:12.3f} {r.deltaLC:+12.3f} {r.deltaAddLC:+12.3f} {r.LC_fact:12.8f} {r.LC_fact_used:13.8f}')

    # --------------------------------------------------------
    # --- Create LCprior fields from the EXACT SAME noLC posterior fields.
    #     Fortran receives already corrected fluxes. No second LC in Fortran.
    def make_lc_flux(self, paths, staged, lc_table):
        rows = []
        staged_lc = {
            'nc': staged['lc_nc'], 'gt3': staged['lc_gt3'],
            'gt3_budget': staged['lc_gt3_budget'], 'config': staged['lc_config'],
            'raw': staged['lc_raw'],
        }
        self.write_config(paths, staged_lc)
        lat_edges = np.deg2rad(np.arange(-90, 91, dtype=np.float64))
        area_lat = 6371000.0**2 * (2 * np.pi / 360) * np.diff(np.sin(lat_edges))
        with xr.open_dataset(staged['nc'], decode_times=True) as ds:
            if ds['flux_ch4_post'].shape != (self.ntime, 180, 360):
                raise ValueError('D5 noLC field shape mismatch before LC application')
            nc, variable = self.write_nc_header(staged['lc_nc'])
            variable.long_name = b'CH4 posterior emissions scaled with LC_fact_used'
            nc.loss_correction = b'PRIOR-derived LC: SYO December obs / SPO PRIOR ACTM reference; LC_fact_used from case CSV'
            nc.source_posterior = str(paths['nc']).encode('ascii')
            nc.source_lc = str(paths['lc_table']).encode('ascii')
            nc.lc_applied_column = b'LC_fact_used'
            try:
                with staged['lc_raw'].open('wb') as raw:
                    for m in range(self.ntime):
                        year, month = self.yr_s + m//12, m%12 + 1
                        src = np.asarray(ds['flux_ch4_post'].isel(time=m).values, dtype=np.float64)
                        if not np.isfinite(src).all():
                            raise ValueError('Nonfinite noLC flux in ' + str((year, month)))
                        original = float(lc_table.loc[year, 'LC_fact'])
                        used = float(lc_table.loc[year, 'LC_fact_used'])
                        field = np.asarray(src * used, dtype=np.float32, order='C')
                        if not np.isfinite(field).all():
                            raise ValueError('Nonfinite corrected LC flux in ' + str((year, month)))
                        seconds = calendar.monthrange(year, month)[1] * 86400
                        scale = area_lat[:, None] * seconds * 1.e-9
                        a = float(np.sum(src * scale))
                        b = float(np.sum(field.astype(np.float64) * scale))
                        if abs(b - a*used) > 3.e-7 * max(1., abs(b)):
                            raise RuntimeError('LC monthly mass mismatch: ' + str((year, month)))
                        rows.append((year, month, original, used, a, a*original, b, b-a, a*(used-original), int((field < 0).sum())))
                        variable[m, :, :] = field
                        raw.write(field.tobytes(order='C'))
            finally:
                nc.close()
            self.convert_gt3(staged_lc, paths['lc_diag'] / 'fortran.log')
        if staged['lc_gt3'].stat().st_size != self.ntime * 33808:
            raise RuntimeError('D5 LC GT3 output has unexpected length')
        cols = ['year', 'month', 'LC_fact', 'LC_fact_used', 'noLC_Tg_month', 'LC_original_Tg_month', 'LC_Tg_month', 'delta_Tg_month', 'Additional_Tg_month', 'negative_cells']
        budget = pd.DataFrame(rows, columns=cols)
        gt3 = pd.read_csv(staged['lc_gt3_budget'])
        if not np.array_equal(gt3[['year', 'month']].to_numpy(), budget[['year', 'month']].to_numpy()):
            raise RuntimeError('D5 LC GT3 calendar mismatch')
        if not np.allclose(gt3.input_Tg_month, budget.LC_Tg_month, rtol=3.e-7, atol=1.e-7):
            raise RuntimeError('D5 LC NetCDF/GT3 budget mismatch')
        if not np.allclose(gt3.gt3_Tg_month, budget.LC_Tg_month, rtol=3.e-7, atol=1.e-7):
            raise RuntimeError('D5 LC GT3 mass mismatch')
        budget['GT3_Tg_month'] = gt3.gt3_Tg_month
        annual = budget.groupby('year', as_index=False).agg(noLC_Tg_year=('noLC_Tg_month', 'sum'), LC_Tg_year=('LC_Tg_month', 'sum'), delta_Tg_year=('delta_Tg_month', 'sum'), LC_fact=('LC_fact', 'first'), LC_fact_used=('LC_fact_used', 'first'), Additional_Tg_year=('Additional_Tg_month', 'sum'), LC_original_Tg_year=('LC_original_Tg_month', 'sum'), GT3_Tg_year=('GT3_Tg_month', 'sum'))
        counts = budget.groupby('year')['month'].nunique()
        if (counts != 12).any() or not np.array_equal(annual.year.to_numpy(), lc_table.index.to_numpy()):
            raise ValueError('D5 LC must have 12 months in every year')
        if not np.allclose(annual.noLC_Tg_year, lc_table.noLC, rtol=3.e-7, atol=1.e-7):
            raise RuntimeError('D5 LC actual noLC annual budget mismatch')
        if not np.allclose(annual.Additional_Tg_year, lc_table.deltaAddLC, rtol=3.e-7, atol=1.e-7):
            raise RuntimeError('D5 LC additional annual mass mismatch')
        if not np.allclose(annual.LC_Tg_year, lc_table.withAddLC, rtol=3.e-7, atol=1.e-7):
            raise RuntimeError('D5 LC corrected annual mass mismatch')
        budget.to_csv(paths['lc_diag'] / 'monthly_budget.csv', index=False)
        annual.to_csv(paths['lc_diag'] / 'annual_budget.csv', index=False)
        self.print_lc_table(lc_table)
        print('D5 LC PRIOR: PASS')

    # --------------------------------------------------------
    # --- Annual APR + CORR = POST budget, following the legacy check_gtotal.
    #     Monthly values are actual calendar-month masses (Tg CH4/month).
    #     Annual totals are sums over all months (Tg CH4/calendar year).
    def diagnostics(self, paths):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        budget = pd.read_csv(paths['budget'])
        regions = pd.read_csv(paths['regional'])
        if len(budget) != self.ntime or len(regions) != 54 * self.ntime:
            raise ValueError('D5 incomplete diagnostic budgets')
        if not np.isfinite(budget.select_dtypes(include='number').values).all():
            raise ValueError('Nonfinite D5 budget')
        if not np.allclose(budget.post_Tg_month, budget.prior_Tg_month + budget.correction_Tg_month,
                           rtol=3.e-7, atol=1.e-7):
            raise ValueError('Posterior monthly mass mismatch')
        if not np.allclose(budget.gt3_Tg_month, budget.post_Tg_month, rtol=3.e-7, atol=1.e-7):
            raise ValueError('GT3 monthly mass mismatch')
        if not np.allclose(regions.tdi_Tg_per_365d_year, regions.gridded_Tg_per_365d_year,
                           rtol=3.e-7, atol=2.e-8):
            raise ValueError('D5 regional budget mismatch')

        # --- Keep the original monthly budget. Annual values are sums, not December snapshots.
        month_counts = budget.groupby('year')['month'].nunique()
        if len(month_counts) != self.yr_e-self.yr_s+1 or (month_counts != 12).any():
            raise ValueError('D5 annual budget requires all 12 months for every year')
        annual = budget.groupby('year', as_index=False).agg(
            APR_Tg_year=('prior_Tg_month', 'sum'),
            CORR_Tg_year=('correction_Tg_month', 'sum'),
            POST_Tg_year=('post_Tg_month', 'sum'),
            GT3_Tg_year=('gt3_Tg_month', 'sum'),
            negative_cells_max=('negative_cells', 'max'),
        )
        annual['balance_Tg_year'] = annual.POST_Tg_year - annual.APR_Tg_year - annual.CORR_Tg_year
        annual.to_csv(paths['diag'] / 'annual_budget.csv', index=False)
        if not np.allclose(annual.APR_Tg_year + annual.CORR_Tg_year, annual.POST_Tg_year,
                           rtol=3.e-7, atol=1.e-7):
            raise ValueError('Posterior annual mass mismatch')

        core = regions[(regions.year >= 2000) & (regions.year <= 2024)]
        stats = core.groupby('region')['tdi_Tg_per_365d_year'].agg(['mean', 'std']).reset_index()
        stats.to_csv(paths['diag'] / 'regional_2000_2024.csv', index=False)
        top = stats.assign(absm=lambda x: x['mean'].abs()).nlargest(12, 'absm')

        fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
        axes[0, 0].plot(annual.year, annual.APR_Tg_year, label='APR')
        axes[0, 0].plot(annual.year, annual.POST_Tg_year, label='POST')
        axes[0, 0].set_ylabel('Tg CH4 / calendar year')
        axes[0, 0].set_title('Annual APR and POST')
        axes[0, 0].legend()
        axes[0, 1].plot(annual.year, annual.CORR_Tg_year, label='CORR')
        axes[0, 1].axhline(0, color='gray', lw=0.8)
        axes[0, 1].set_ylabel('Tg CH4 / calendar year')
        axes[0, 1].set_title('Annual D4 correction: POST - APR')
        dates = pd.to_datetime(dict(year=budget.year, month=budget.month, day=1))
        axes[1, 0].plot(dates, budget.prior_Tg_month, label='APR', alpha=0.7)
        axes[1, 0].plot(dates, budget.post_Tg_month, label='POST')
        axes[1, 0].set_ylabel('Tg CH4 / calendar month')
        axes[1, 0].legend()
        axes[1, 1].barh(top.region.astype(str), top['mean'])
        axes[1, 1].axvline(0, color='gray', lw=0.8)
        axes[1, 1].set_xlabel('Tg CH4 / 365-day year')
        axes[1, 1].set_title('Top regional signed corrections')
        for ax in axes.flat:
            ax.grid(alpha=0.2)
        fig.suptitle('D5 POST: ' + self.case + ' / no LossCorr / ' + self.icase)
        fig.savefig(paths['diag'] / 'post_overview.png', dpi=140)
        plt.close(fig)

        # --- Print the same three quantities as the original df5_ch4_grd check_gtotal.
        table = [
            'D5 annual global CH4 fluxes [' + self.case + ', Tg CH4/calendar year]',
            '  Year         APR         CORR         POST          GT3',
        ]
        for row in annual.itertuples(index=False):
            table.append(f'  {int(row.year):4d} {row.APR_Tg_year:11.3f} {row.CORR_Tg_year:+12.3f} {row.POST_Tg_year:12.3f} {row.GT3_Tg_year:12.3f}')
        core_annual = annual[(annual.year >= 2000) & (annual.year <= 2024)]
        if len(core_annual):
            mean_apr = float(core_annual.APR_Tg_year.mean())
            mean_corr = float(core_annual.CORR_Tg_year.mean())
            mean_post = float(core_annual.POST_Tg_year.mean())
            table.append('')
            table.append('Core 2000-2024, mean Tg CH4/year:')
            table.append(f'APR = {mean_apr:.4f}   CORR = {mean_corr:+.4f}   POST = {mean_post:.4f}')
            table.append(f'Check APR + CORR - POST = {mean_apr + mean_corr - mean_post:+.3e} Tg/year')
        else:
            table.append('Core 2000-2024: not in selected calendar years')
        table.append('APR + CORR = POST; LossCorr NOT APPLIED')
        print('\n'.join(table))

        lines = [
            'D5 POST / ' + self.case + ' / ' + self.icase,
            'Loss correction: NOT APPLIED',
            'Prior: ' + str(paths['prior']),
            'D4 sources: ' + str(paths['source']),
            'Posterior: ' + str(paths['nc']),
            'Period: ' + str(self.yr_s) + '-' + str(self.yr_s + (self.ntime - 1) // 12),
            '',
            *table,
            '',
            'Max relative NC->GT3 budget error: ' + str(float(np.max(np.abs(budget.gt3_rel_error)))),
            'Max monthly negative cells: ' + str(int(budget.negative_cells.max())),
            'Global/regional monthly budgets: PASS',
            '1999 is inversion boundary, excluded from core means',
            'D4 native TDI coefficients: Tg CH4 per 365-day year',
            'Monthly budget columns: Tg CH4/calendar month',
            'Annual totals: Tg CH4/calendar year',
            'NC and GT3 fields: kg CH4 m-2 s-1',
        ]
        (paths['diag'] / 'diagnostic_report.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
        print('D5 max NC->GT3 relative budget error:', float(np.max(np.abs(budget.gt3_rel_error))))
        print('D5 max monthly negative cells:', int(budget.negative_cells.max()))
        print('D5 global/regional monthly budgets: PASS')

    # --------------------------------------------------------
    # --- Diagnose spatial POST fields, without recalculating NC or GT3.
    def plot_post(self, paths):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        for key in ('prior', 'nc', 'budget', 'regional'):
            self.check_file(paths[key])

        budget = pd.read_csv(paths['budget'])
        regions = pd.read_csv(paths['regional'])
        annual_file = paths['diag'] / 'annual_budget.csv'
        if not annual_file.is_file():
            self.diagnostics(paths)
        annual = pd.read_csv(annual_file)

        core = budget.loc[(budget.year >= 2000) & (budget.year <= 2024)].copy()
        if core.empty:
            raise ValueError('D5 spatial diagnostic requires months from 2000-2024')
        if not np.isfinite(core[['prior_Tg_month', 'correction_Tg_month',
                                 'post_Tg_month']].to_numpy()).all():
            raise ValueError('D5 nonfinite monthly budgets')
        core_annual = annual.loc[(annual.year >= 2000) & (annual.year <= 2024)].copy()

        prior_acc = np.zeros((180, 360), dtype=np.float64)
        post_acc = np.zeros((180, 360), dtype=np.float64)
        total_days = 0
        with xr.open_dataset(paths['prior']) as prior_nc, xr.open_dataset(paths['nc']) as post_nc:
            ilat, ilon = self.check_prior_nc(prior_nc)
            if ('flux_ch4_post' not in post_nc or
                    post_nc['flux_ch4_post'].dims != ('time', 'lat', 'lon') or
                    post_nc['flux_ch4_post'].shape != (self.ntime, 180, 360)):
                raise ValueError('D5 posterior NetCDF shape or variables invalid')
            post_time = pd.to_datetime(post_nc.time.values)
            expected_time = pd.date_range(str(self.yr_s) + '-01-01', periods=self.ntime, freq='MS')
            if not np.array_equal(post_time.values, expected_time.values):
                raise ValueError('D5 posterior time coordinate mismatch')
            if not np.allclose(post_nc.lat.values, np.arange(-89.5, 90, 1), atol=1e-4) or \
                    not np.allclose(post_nc.lon.values, np.arange(-179.5, 180, 1), atol=1e-4):
                raise ValueError('D5 posterior longitude/latitude coordinate mismatch')

            for rec in core.itertuples(index=False):
                y, m = int(rec.year), int(rec.month)
                prior_index = (y - 1998) * 12 + m - 1
                post_index = (y - self.yr_s) * 12 + m - 1
                prior = np.asarray(prior_nc.flux_ch4_prior.isel(time=prior_index).values, dtype=np.float64)
                post = np.asarray(post_nc.flux_ch4_post.isel(time=post_index).values, dtype=np.float64)
                prior = prior[np.ix_(ilat, ilon)]
                if not np.isfinite(prior).all() or not np.isfinite(post).all():
                    raise ValueError('D5 spatial diagnostic contains NaN/Inf: ' + str((y, m)))
                days = calendar.monthrange(y, m)[1]
                prior_acc += prior * days
                post_acc += post * days
                total_days += days

        # --- Day-weighted mean flux density, ng CH4 m-2 s-1 (1 kg = 1e12 ng)
        apr_map = prior_acc * (1.e12 / total_days)
        post_map = post_acc * (1.e12 / total_days)
        corr_map = post_map - apr_map
        region_stats = regions.loc[(regions.year >= 2000) & (regions.year <= 2024)].groupby(
            'region')['tdi_Tg_per_365d_year'].mean()
        top_regions = region_stats.loc[region_stats.abs().nlargest(12).index].sort_values()

        fig, axes = plt.subplots(2, 3, figsize=(16, 9), constrained_layout=True)
        axes[0, 0].plot(core_annual.year, core_annual.APR_Tg_year, label='APR')
        axes[0, 0].plot(core_annual.year, core_annual.POST_Tg_year, label='POST')
        axes[0, 0].set_title('Global CH4 emissions')
        axes[0, 0].set_ylabel('Tg CH4 / year')
        axes[0, 0].legend()
        axes[0, 1].plot(core_annual.year, core_annual.CORR_Tg_year)
        axes[0, 1].axhline(0, c='0.5', lw=0.8)
        axes[0, 1].set_title('Global correction: POST - APR')
        axes[0, 1].set_ylabel('Tg CH4 / year')
        axes[0, 2].barh(top_regions.index.astype(str), top_regions.values)
        axes[0, 2].axvline(0, c='0.5', lw=0.8)
        axes[0, 2].set_title('Largest regional mean corrections')
        axes[0, 2].set_xlabel('Tg CH4 / 365-day year')

        # --- Same scale for APR and POST, zero-centered scale for CORR
        bounds = np.nanpercentile(np.r_[apr_map.ravel(), post_map.ravel()], [2, 98])
        if bounds[0] >= bounds[1]:
            bounds = [float(min(apr_map.min(), post_map.min())),
                      float(max(apr_map.max(), post_map.max())) + 1.e-12]
        delta_max = max(float(np.nanpercentile(np.abs(corr_map), 98)), 1.e-12)
        for ax, arr, name, opts in [
            (axes[1, 0], apr_map, 'APR', dict(cmap='viridis', vmin=bounds[0], vmax=bounds[1])),
            (axes[1, 1], post_map, 'POST', dict(cmap='viridis', vmin=bounds[0], vmax=bounds[1])),
            (axes[1, 2], corr_map, 'POST - APR', dict(cmap='RdBu_r', vmin=-delta_max, vmax=delta_max)),
        ]:
            im = ax.imshow(arr, extent=[-180, 180, -90, 90], origin='lower',
                           aspect='auto', interpolation='nearest', **opts)
            ax.set_title(name + ' spatial mean (2000-2024)')
            ax.set_xlabel('Longitude')
            ax.set_ylabel('Latitude')
            fig.colorbar(im, ax=ax, shrink=0.73, label='ng CH4 m-2 s-1')
        for ax in axes[0, :]:
            ax.grid(alpha=0.2)
        fig.suptitle('D5 posterior diagnostics: ' + self.case + ' / ' + self.icase + ' / no LC')
        paths['diag'].mkdir(parents=True, exist_ok=True)
        outfile = paths['diag'] / 'post_diagnostics.png'
        fig.savefig(outfile, dpi=160)
        plt.close(fig)

        print('D5 posterior spatial diagnostics:', outfile)
        print('D5 core mean APR [Tg/year]:', round(float(core_annual.APR_Tg_year.mean()), 4))
        print('D5 core mean CORR [Tg/year]:', round(float(core_annual.CORR_Tg_year.mean()), 4))
        print('D5 core mean POST [Tg/year]:', round(float(core_annual.POST_Tg_year.mean()), 4))
        print('D5 max negative grid cells / month:', int(core.negative_cells.max()))
        return outfile

    # --------------------------------------------------------
    # --- 324 POST months: NetCDF -> Python temporary raw -> Fortran -> GT3
    def run(self, prior='p30', unc='ctl', model='inv1', dry_run=False):
        paths = self.get_paths(prior, unc, model)
        self.check_full_years()
        for key in ('source', 'prior', 'mask', 'basis'):
            self.check_file(paths[key])
        print('D5 POST:', self.case, self.icase, prior, unc, model)
        print('D1 prior NetCDF:', paths['prior'])
        print('D4 sources:', paths['source'])
        print('Posterior:', paths['nc'])
        print('GT3:', paths['gt3'])
        print('LCprior NetCDF:', paths['lc_nc'])
        print('LCprior GT3:', paths['lc_gt3'])
        print('LC from PRIOR burden:', paths['burden'])
        print('LC working table:', paths['lc_table'])
        if dry_run:
            return
        if sys.byteorder != 'little':
            raise RuntimeError('D5 Fortran streaming expects little-endian host')
        factors = self.calculate_prior_lc(paths)
        tdi = self.read_sources(paths['source'])
        region, basis, area_lat, totals, counts = self.read_regions(paths, tdi)
        self.build_fortran()
        paths['nc'].parent.mkdir(parents=True, exist_ok=True)
        paths['diag'].mkdir(parents=True, exist_ok=True)
        paths['lc_diag'].mkdir(parents=True, exist_ok=True)
        flux_scale = 365 * 86400 * 1.e-9
        with xr.open_dataset(paths['prior'], decode_times=True) as prior_ds:
            ilat, ilon = self.check_prior_nc(prior_ds)
            # --- Do not modify source prior or D4 files
            with tempfile.TemporaryDirectory(prefix='_stage_', dir=paths['diag']) as td:
                td = Path(td)
                staged = {
                    'nc': td / 'posterior.nc',
                    'raw': td / 'posterior_float32.bin',
                    'gt3': td / 'posterior.gt3',
                    'gt3_budget': td / 'gt3_budget.csv',
                    'config': td / 'post_config.nml',
                    'lc_nc': td / 'lcprior.nc',
                    'lc_raw': td / 'lcprior_float32.bin',
                    'lc_gt3': td / 'lcprior.gt3',
                    'lc_gt3_budget': td / 'lc_gt3_budget.csv',
                    'lc_config': td / 'lc_config.nml',
                    'lc_table': td / paths['lc_table'].name,
                }
                self.write_config(paths, staged)
                logfile = paths['diag'] / 'fortran.log'
                rows = []
                reg_rows = []
                nc, nc_flux = self.write_nc_header(staged['nc'])
                try:
                    with staged['raw'].open('wb') as raw:
                        for m in range(self.ntime):
                            year, month = self.yr_s + m // 12, m % 12 + 1
                            prior_index = (year - 1998) * 12 + month - 1
                            field = np.asarray(prior_ds['flux_ch4_prior'].isel(time=prior_index).values,
                                               dtype=np.float64)
                            field = field[np.ix_(ilat, ilon)]
                            if not np.isfinite(field).all():
                                raise ValueError('Invalid D1 prior flux: ' + str((year, month)))
                            factor = np.zeros(55, dtype=np.float64)
                            good = totals[1:] > 0
                            factor[1:][good] = tdi[m, good] / totals[1:][good]
                            correction = basis * factor[region]
                            post64 = field + correction
                            post = np.asarray(post64, dtype=np.float32, order='C')
                            if not np.isfinite(post).all():
                                raise ValueError('Nonfinite posterior flux')
                            seconds = calendar.monthrange(year, month)[1] * 86400
                            scale = area_lat[:, None] * seconds * 1.e-9
                            prior_mass = float(np.sum(field * scale))
                            post_mass = float(np.sum(post.astype(np.float64) * scale))
                            correction_mass = float(np.sum(tdi[m, :]) * seconds / (365 * 86400))
                            actual_corr = float(np.sum(correction * scale))
                            abs_total = float(np.sum(np.abs(post) * scale))
                            tol = 3.e-7 * max(abs_total, 1.e-6)
                            if abs(prior_mass + correction_mass - post_mass) > tol:
                                raise RuntimeError('D5 mass budget mismatch: ' + str((year, month)))
                            if abs(actual_corr - correction_mass) > 3.e-8 * max(1., abs(correction_mass)):
                                raise RuntimeError('D5 gridded correction mismatch')
                            region_mass = np.bincount(region.ravel(),
                                  weights=(correction * area_lat[:, None] * flux_scale).ravel(), minlength=55)
                            if not np.allclose(region_mass[1:], tdi[m, :], rtol=3.e-7, atol=2.e-8):
                                raise RuntimeError('D5 region balance mismatch: ' + str((year, month)))
                            for r in range(1, 55):
                                reg_rows.append((year, month, r, tdi[m, r - 1], region_mass[r], counts[r]))
                            rows.append((year, month, prior_mass, correction_mass, post_mass,
                                         int((post < 0).sum()), float(post.min()), float(post.max())))
                            nc_flux[m, :, :] = post
                            raw.write(post.tobytes(order='C'))
                finally:
                    nc.close()
                self.convert_gt3(staged, logfile)
                if staged['gt3'].stat().st_size != self.ntime * 33808:
                    raise RuntimeError('D5 GT3 unexpected size')
                nc_verify = xr.open_dataset(staged['nc'])
                try:
                    if nc_verify['flux_ch4_post'].shape != (self.ntime, 180, 360):
                        raise RuntimeError('D5 NetCDF output wrong shape')
                finally:
                    nc_verify.close()
                budget = pd.DataFrame(rows, columns=['year', 'month', 'prior_Tg_month',
                            'correction_Tg_month', 'post_Tg_month', 'negative_cells', 'min_post', 'max_post'])
                fbudget = pd.read_csv(staged['gt3_budget'])
                if not np.array_equal(budget[['year', 'month']].values, fbudget[['year', 'month']].values):
                    raise RuntimeError('D5 GT3 calendar mismatch')
                if not np.allclose(fbudget.input_Tg_month, budget.post_Tg_month, rtol=3.e-7, atol=1.e-7):
                    raise RuntimeError('D5 NC/GT3 input budget mismatch')
                budget['gt3_Tg_month'] = fbudget['gt3_Tg_month']
                budget['gt3_rel_error'] = fbudget['gt3_rel_error']
                region_df = pd.DataFrame(reg_rows, columns=['year', 'month', 'region',
                         'tdi_Tg_per_365d_year', 'gridded_Tg_per_365d_year', 'land_grid_cells'])
                budget.to_csv(paths['budget'], index=False)
                region_df.to_csv(paths['regional'], index=False)
                self.diagnostics(paths)
                lc_table = self.write_lc_table(budget, factors, staged['lc_table'])
                self.make_lc_flux(paths, staged, lc_table)
                staged['nc'].replace(paths['nc'])
                staged['gt3'].replace(paths['gt3'])
                staged['lc_nc'].replace(paths['lc_nc'])
                staged['lc_gt3'].replace(paths['lc_gt3'])
                paths['lc_table'].parent.mkdir(parents=True, exist_ok=True)
                staged['lc_table'].replace(paths['lc_table'])
                print('D5 LC working table:', paths['lc_table'])
        print('D5 POST noLC + LCprior: PASS')


# ============================================================
# === D5 diagnostics only: existing NetCDF + budget CSV, no D5 recomputation

def run_diagnostics_stage(case='CYC', dry_run=False):
    old = os.environ.get('GCP_CASE')
    os.environ['GCP_CASE'] = str(case).upper()
    try:
        obj = PostFlux(case=case)
        paths = obj.get_paths()
        print('D5 diagnostics:', obj.case, obj.icase)
        print('Posterior:', paths['nc'])
        print('Diagnostics:', paths['diag'])
        if dry_run:
            return
        obj.check_file(paths['nc'])
        obj.check_file(paths['budget'])
        obj.check_file(paths['regional'])
        obj.diagnostics(paths)
        obj.plot_post(paths)
    finally:
        if old is None:
            os.environ.pop('GCP_CASE', None)
        else:
            os.environ['GCP_CASE'] = old


# ============================================================
# === _main.py entry point

def run_stage(case='CYC', dry_run=False):
    old = os.environ.get('GCP_CASE')
    os.environ['GCP_CASE'] = str(case).upper()
    try:
        PostFlux(case=case).run(dry_run=dry_run)
    finally:
        if old is None:
            os.environ.pop('GCP_CASE', None)
        else:
            os.environ['GCP_CASE'] = old


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', required=True, choices=['CYC', 'INCA'])
    parser.add_argument('--prior', default='p30', choices=['p30', 'p50', 'p99'])
    parser.add_argument('--unc', default='ctl', choices=['ctl', 'ux2', 'ux4'])
    parser.add_argument('--model', default='inv1')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--diagnostics-only', action='store_true', help='Reprint APR/CORR/POST from existing D5 budget CSV, without rebuilding outputs')
    args = parser.parse_args()
    if args.diagnostics_only and args.dry_run:
        parser.error('--diagnostics-only cannot be combined with --dry-run')
    os.environ['GCP_CASE'] = args.case
    obj = PostFlux(case=args.case)
    if args.diagnostics_only:
        paths = obj.get_paths(prior=args.prior, unc=args.unc, model=args.model)
        obj.check_file(paths['budget'])
        obj.check_file(paths['regional'])
        obj.diagnostics(paths)
    else:
        obj.run(prior=args.prior, unc=args.unc, model=args.model, dry_run=args.dry_run)
