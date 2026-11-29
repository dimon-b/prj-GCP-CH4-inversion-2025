# -*- coding: utf-8 -*-
"""D6: GCP/GMB2025 submission NetCDF products, one CYC or INCA case.

Consolidates t1_write_nc_flux, t3_write_nc_sink, t4_write_3D_conc,
and t5_write_comparison. The historical t9 scripts are superseded by t1.

D1 prior: 1998-2026 (348 months); D5 posterior: 1999-2025 (324).
Submission: STRICTLY 2000-2024 (300 months); receptor comparisons may be
irregular in time, but are restricted to this period and must match by time.

Only the case selected by _main.py is processed. No old t* imports,
no external Fortran, no automatic forward ACTM execution.
Missing sink text can be calculated directly from monthly GT3, following
t3_ch4_sink.f90; existing sink files are never overwritten.
"""

import os
import calendar
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

import _set_case


class Submit(_set_case.SetCase):

    def __init__(self, case=None):
        super().__init__()
        self.case = self.hcase
        if case is not None and str(case).upper() != self.case:
            raise ValueError('D6 case mismatch: ' + str(case) + ' != ' + self.case)
        self.model = 'inv1'
        self.prior = 'p30'
        self.unc = 'ctl'
        default_flux = {'CYC': 'noLC', 'INCA': 'LCprior'}[self.case]
        self.flux_variant = os.environ.get('CH4_D6_FLUX_VARIANT', default_flux)
        if self.flux_variant not in ('noLC', 'LCprior'):
            raise ValueError('CH4_D6_FLUX_VARIANT must be noLC or LCprior')
        self.start_year = int(self.years_nc[0])
        self.end_year = int(self.years_nc[1])
        self.months = [(y, m) for y in range(self.start_year, self.end_year + 1)
                       for m in range(1, 13)]
        if (self.start_year, self.end_year, len(self.months)) != (2000, 2024, 300):
            raise ValueError('D6 submission period must be exactly 2000-2024 (300 months)')
        self.root = Path(self.project_root)
        self.results = Path(self.inv_wrk_dir)
        self.output = self.results / 'nc_out'
        self.suffix = 'Transcom' if self.case == 'CYC' else 'INCA'
        self.prefix = 'MIROC4-ACTM_'
        stem = f'{self.icase}_{self.case.lower()}_{self.prior}_{self.unc}_{self.model}'
        self.prior_full = Path(self.flx_apr_dir) / self.flx_apr_nc_full
        self.post_flux = self.results / 'flux2d' / f'{stem}_{self.flux_variant}.nc'
        # --- Final forward ACTM directories (2026-11-29).
        prior_h = {
            'CYC': 'CH4_t42l67_CYC_apr_H_261119',
            'INCA': 'CH4_t42l67_INCA_apr_H_261119',
        }
        post_h = {
            'CYC': 'CH4_t42l67_CYC_pst_H_261124',
            'INCA': 'CH4_t42l67_INCA_pst_H_261128',
        }
        post_m = {
            'CYC': 'CH4_t42l67_CYC_pst_M_261123',
            'INCA': 'CH4_t42l67_INCA_pst_M_261127',
        }
        self.post_monthly = Path(os.environ.get('CH4_D6_POST_M_DIR',
                                  str(self.root / 'trout_MIROC' / post_m[self.case])))
        self.grz = Path(os.environ.get('CH4_D6_GRZ',
                        '/S/home01/G5070/y0715/MIROC4.0/data/a_data/t42/grz'))
        self.prior_hourly = Path(os.environ.get('CH4_D6_PRIOR_H_DIR',
                                  str(self.root / 'trout_MIROC' / prior_h[self.case])))
        self.post_hourly = Path(os.environ.get('CH4_D6_POST_H_DIR',
                                  str(self.root / 'trout_MIROC' / post_h[self.case])))
        # --- One shared hourly meteorology archive for both chemistry cases.
        self.shared_met_dir = Path(os.environ.get('CH4_D6_SHARED_MET_DIR', str(self.root / 'trout_MIROC' / 'CH4_t42l67_CYC_apr_H_261119')))
        self.org_receptors = Path(os.environ.get('CH4_D6_RECEPTORS_DIR',
                                      str(self.root / 'submition' / 'receptors')))
        # --- Monthly sink inputs and outputs belong to the same model run.
        prior_m = {
            'CYC': 'CH4_t42l67_CYC_apr_M_261125',
            'INCA': 'CH4_t42l67_INCA_apr_M_261129',
        }
        self.prior_loss_dir = Path(os.environ.get('CH4_D6_PRIOR_LOSS_DIR') or os.environ.get('CH4_D6_PRIOR_M_DIR') or str(self.root / 'trout_MIROC' / prior_m[self.case]))
        self.post_loss_dir = Path(os.environ.get('CH4_D6_POST_LOSS_DIR', str(self.post_monthly)))
        if self.prior_loss_dir is not None and self.prior_loss_dir.resolve() == self.post_loss_dir.resolve():
            raise ValueError('D6 PRIOR and POST sink directories must differ')
        self.sink_prior = self.prior_loss_dir / f'sink_prior_{self.model}.txt' if self.prior_loss_dir is not None else None
        self.sink_post = self.post_loss_dir / f'sink_post_{self.model}.txt'
        if self.flux_variant != default_flux:
            needed = ('CH4_D6_POST_M_DIR', 'CH4_D6_POST_H_DIR')
            missing = [key for key in needed if not os.environ.get(key, '').strip()]
            if missing:
                raise ValueError('D6 non-default flux variant requires matching forward-model inputs; set: ' + ', '.join(missing))

    # ------------------------------------------------------------
    # --- Metadata and times
    @staticmethod
    def nc_module():
        try:
            import netCDF4
        except ImportError as exc:
            raise RuntimeError('D6 requires netCDF4 (used by the original t* scripts)') from exc
        return netCDF4

    @staticmethod
    def must_exist(path):
        path = Path(path)
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError('D6 required input missing/empty: ' + str(path))
        return path

    @staticmethod
    def month_keys(nc, coord='time'):
        n4 = Submit.nc_module()
        if coord not in nc.variables:
            raise ValueError('D6 missing time coordinate: ' + str(nc.filepath()))
        time = nc.variables[coord]
        if 'units' not in time.ncattrs():
            raise ValueError('D6 time has no CF units: ' + str(nc.filepath()))
        dates = n4.num2date(time[:], units=time.units,
                            calendar=getattr(time, 'calendar', 'standard'))
        return [(int(t.year), int(t.month)) for t in dates]

    @staticmethod
    def match_months(actual, required, name, exact=False):
        if len(set(actual)) != len(actual):
            raise ValueError('D6 duplicate months in ' + name)
        indices = {key: i for i, key in enumerate(actual)}
        missing = [key for key in required if key not in indices]
        if missing:
            raise ValueError('D6 incomplete 2000-2024 period in ' + name +
                             '; missing ' + str(len(missing)) + ' month(s), first: ' + str(missing[:6]))
        if exact and (len(actual) != len(required) or actual != required):
            raise ValueError('D6 unexpected source period in ' + name +
                             '; expected ' + str(required[0]) + '..' + str(required[-1]))
        return [indices[key] for key in required]

    def time_values(self):
        n4 = self.nc_module()
        # Original t1/t3 convention: 16th of month except February 15th.
        days = [self.mdays[m - 1] for _, m in self.months]
        dates = [datetime(y, m, d) for (y, m), d in zip(self.months, days)]
        return n4.date2num(dates, units='hours since 1970-01-01 00:00:00',
                           calendar='gregorian')

    def meta(self, nc, label):
        nc.description = label + ', GCP/GMB 2025, MIROC4-ACTM and TDI inversion'
        nc.Institution = 'Japan Agency for Marine-Earth Science and Technology (JAMSTEC) and Chiba University'
        nc.Contact = 'd.belikov@chiba-u.jp and prabir@jamstec.go.jp'
        nc.Additional_Info = 'MIROC4-ACTM forward simulation and time-independent Bayesian inversion'
        nc.chemistry = self.case
        nc.inversion = f'{self.icase} {self.prior} {self.unc} {self.model}'
        nc.flux_variant = self.flux_variant
        nc.submission_period = '2000-01 through 2024-12 (300 months)'

    @staticmethod
    def add_time(nc, times, name='time'):
        nc.createDimension(name, len(times))
        t = nc.createVariable(name, 'f8', (name,))
        t.units = 'hours since 1970-01-01 00:00:00'
        t.calendar = 'gregorian'
        t[:] = times

    @staticmethod
    def add_grid(nc, lat, lon):
        nc.createDimension('lat', len(lat))
        nc.createDimension('lon', len(lon))
        vlat = nc.createVariable('lat', 'f4', ('lat',))
        vlon = nc.createVariable('lon', 'f4', ('lon',))
        vlat.units = 'degrees_north'
        vlon.units = 'degrees_east'
        vlat[:] = lat
        vlon[:] = lon
        area_lat = (6371000.0 ** 2 * 2 * np.pi / len(lon) *
                    np.diff(np.sin(np.deg2rad(np.linspace(-90, 90, len(lat) + 1)))))
        carea = nc.createVariable('carea', 'f8', ('lat',))
        carea.units = 'm2'
        carea[:] = area_lat

    @staticmethod
    def add_flux(nc, name):
        v = nc.createVariable(name, 'f4', ('time', 'lat', 'lon'),
                              zlib=True, complevel=1, chunksizes=(1, 180, 360))
        v.units = 'g-CH4/m2/month'
        return v

    def names(self):
        pre = self.prefix
        suf = 'SURF_OH_' + self.suffix
        return {
            'total': self.output / f'{pre}totflux_GMB_{suf}_soil.nc',
            'category': self.output / f'{pre}catflux_GMB_{suf}.nc',
            'sink': self.output / f'{pre}sink_GMB_{suf}.nc',
            'conc': self.output / f'{pre}CH4conc_GMB_{suf}.nc',
        }

    # ------------------------------------------------------------
    # --- Validate whole product set before starting expensive writing
    def inputs(self):
        return {
            'prior_full': self.prior_full,
            'post_flux': self.post_flux,
            'sink_prior': self.sink_prior,
            'sink_post': self.sink_post,
            'monthly_post_dir': self.post_monthly,
            'hourly_prior_dir': self.prior_hourly,
            'hourly_post_dir': self.post_hourly,
            'receptors_dir': self.org_receptors,
            'shared_met_dir': self.shared_met_dir,
        }

    def paths_report(self):
        print('D6 case:', self.case, '|', self.icase, self.prior, self.unc, self.model)
        print('D6 output period:', self.start_year, '-', self.end_year,
              '|', len(self.months), 'monthly records')
        print('D6 flux version:', self.flux_variant)
        print('D6 shared hourly meteorology:', self.shared_met_dir)
        for label, path in self.inputs().items():
            status = 'NOT CONFIGURED' if path is None else ('OK' if path.exists() else 'MISSING')
            if label in ('sink_prior', 'sink_post') and status == 'MISSING':
                status = 'GENERATE FROM GT3'
            print('  INPUT', label + ':', path, '|', status)
        for label, path in [('sink prior GT3', self.prior_loss_dir),
                            ('sink post GT3', self.post_loss_dir), ('sink GRZ', self.grz)]:
            print('  INPUT', label + ':', path, '|', 'NOT CONFIGURED' if path is None else ('OK' if path.exists() else 'MISSING'))
        for label, path in self.names().items():
            print('  OUTPUT', label + ':', path)
        print('  OUTPUT comparisons:', self.output / (self.prefix + '*_comp_GMB_SURF_OH_' + self.suffix + '.nc'))

    # ------------------------------------------------------------
    # --- Receptors: sample hourly ACTM GT3 at observation coordinates
    def get_obs_df(self, path):
        df = pd.read_csv(self.must_exist(path))
        df.columns = df.columns.str.strip()
        aliases = {'time': 'dateTime', 'lat': 'latitude', 'lon': 'longitude', 'altitude(m)': 'altitude'}
        df = df.rename(columns={key: val for key, val in aliases.items() if key in df and val not in df})
        cols = ['dateTime', 'latitude', 'longitude', 'altitude']
        missing = [col for col in cols if col not in df]
        if missing:
            raise ValueError('D6 missing receptor columns: ' + str(missing) + ' in ' + str(path) + '; found: ' + str(list(df.columns)))
        df['dateTime'] = pd.to_datetime(df.dateTime, errors='raise', utc=True).dt.tz_localize(None)
        if df.dateTime.isna().any():
            raise ValueError('D6 missing receptor timestamps: ' + str(path))
        df = df[(df.dateTime >= pd.Timestamp(self.start_year, 1, 1)) &
                (df.dateTime < pd.Timestamp(self.end_year + 1, 1, 1))].copy()
        for col in cols[1:]:
            df[col] = pd.to_numeric(df[col], errors='raise')
        if df.empty or not np.isfinite(df[cols[1:]].to_numpy()).all() or not df.latitude.between(-90, 90).all():
            raise ValueError('D6 empty or invalid receptor coordinates: ' + str(path))
        return df.sort_values('dateTime', kind='stable').reset_index(drop=True)

    def receptor_files(self):
        names = ['CONTRAIL', 'HALO', 'IAGOS-CARIBIC-flask', 'IAGOS-CARIBIC', 'IAGOS-core']
        records = []
        for sid in names:
            org = self.must_exist(self.org_receptors / (sid + '_station.csv'))
            apr = self.prior_hourly / (org.stem + '_gt3_time_out.csv')
            pst = self.post_hourly / (org.stem + '_gt3_time_out.csv')
            records.append((sid, apr, pst, org))
        return records

    def validate_receptor_csv(self, path, obs):
        df = self.get_obs_df(path)
        cols = ['latitude', 'longitude', 'altitude']
        if len(df) != len(obs) or not df.dateTime.equals(obs.dateTime):
            raise ValueError('D6 receptor timestamps/count mismatch: ' + str(path))
        if not np.allclose(df[cols], obs[cols], rtol=0, atol=0.000051):
            raise ValueError('D6 receptor coordinates differ: ' + str(path))
        if 'ch4_a' not in df or not np.isfinite(pd.to_numeric(df.ch4_a, errors='raise')).all():
            raise ValueError('D6 invalid receptor CH4: ' + str(path))
        return df

    # ------------------------------------------------------------
    # --- Hourly GT3: fixed-size UR4 records, direct access by hour
    @staticmethod
    def gt3_record_size():
        return 1024 + 128*64*67*4 + 16

    @staticmethod
    def read_gt3_hour(f, it, quantity):
        import struct
        nbytes = 128*64*67*4
        f.seek(it * Submit.gt3_record_size())
        def marker(expected):
            raw = f.read(4)
            if len(raw) != 4 or struct.unpack('>I', raw)[0] != expected:
                raise ValueError(f'D6 GT3 record marker mismatch: {f.name}, record={it}')
        marker(1024)
        raw = f.read(1024)
        if len(raw) != 1024:
            raise ValueError('D6 truncated GT3 header: ' + str(f.name))
        marker(1024)
        h = [raw[k:k+16].decode('ascii').strip() for k in range(0, 1024, 16)]
        starts = [int(h[29+3*k]) for k in range(3)]
        ends = [int(h[30+3*k]) for k in range(3)]
        if h[37] != 'UR4' or h[28] != 'GLON128' or h[31] != 'GGLA64' or starts != [1, 1, 1] or ends != [128, 64, 67]:
            raise ValueError(f'D6 unexpected GT3 grid/format: {f.name}, {h[28:38]}')
        stamp = datetime.strptime(h[26].replace(' ', ''), '%Y%m%d%H%M%S')
        units = h[15].lower().replace(' ', '')
        allowed = ('m', 'meter', 'metre', 'meters', 'metres') if quantity == 'height' else ('ppb', 'ppbv', 'nmol/mol', 'kg/kg')
        if units not in allowed:
            raise ValueError(f'D6 unsupported {quantity} units: {units}, {f.name}')
        marker(nbytes)
        raw = f.read(nbytes)
        if len(raw) != nbytes:
            raise ValueError('D6 truncated GT3 field: ' + str(f.name))
        marker(nbytes)
        data = np.frombuffer(raw, dtype='>f4').reshape((128, 64, 67), order='F')
        try:
            fill = float(h[38])
        except ValueError:
            fill = np.nan
        return stamp, data, fill, h

    # --- Read only GT3 headers to construct the actual hourly time axis.
    @staticmethod
    def gt3_hour_times(f, nt):
        import struct
        dates = []
        for it in range(nt):
            f.seek(it * Submit.gt3_record_size())
            raw = f.read(1032)
            if len(raw) != 1032 or struct.unpack('>I', raw[:4])[0] != 1024 or struct.unpack('>I', raw[-4:])[0] != 1024:
                raise ValueError(f'D6 invalid GT3 header: {f.name}, record={it}')
            stamp = raw[4+26*16:4+27*16].decode('ascii').strip().replace(' ', '')
            dates.append(datetime.strptime(stamp, '%Y%m%d%H%M%S'))
        return pd.DatetimeIndex(dates)

    # --- Match the closest actual model timestamp; ties select the later record.
    @staticmethod
    def nearest_gt3_hours(times, obs_times):
        model_ns = times.to_numpy(dtype='datetime64[ns]').view('i8')
        obs_ns = pd.DatetimeIndex(obs_times).to_numpy(dtype='datetime64[ns]').view('i8')
        right = np.searchsorted(model_ns, obs_ns).clip(0, len(model_ns)-1)
        left = (right-1).clip(0, len(model_ns)-1)
        return np.where(np.abs(obs_ns-model_ns[left]) < np.abs(model_ns[right]-obs_ns), left, right)

    # --- ACTM T42 Gaussian grid, north to south, GLON128 starts at 0 E.
    @staticmethod
    def receptor_grid():
        lat = np.rad2deg(np.arcsin(np.polynomial.legendre.leggauss(64)[0][::-1]))
        lon = np.arange(128) * (360.0/128)
        return lat, lon

    def get_model_df(self, obs, actm_dir):
        from tqdm import tqdm
        result = obs.reset_index(drop=True).copy()
        values = np.full(len(result), np.nan)
        lat, lon = self.receptor_grid()
        for year, df in result.groupby(result.dateTime.dt.year, sort=True):
            ch4 = self.must_exist(actm_dir / str(year) / ('ch4_' + self.model + '.gt3'))
            z = self.shared_met_path(year, 'height')
            nt = (366 if calendar.isleap(year) else 365) * 24
            rec_size = self.gt3_record_size()
            for path in (ch4, z):
                count, remainder = divmod(path.stat().st_size, rec_size)
                if remainder or count != nt:
                    raise ValueError(f'D6 invalid hourly GT3 size: {path}; records={count}, expected={nt}, remainder={remainder}')
            with open(ch4, 'rb') as fq, open(z, 'rb') as fz:
                tq, _, _, hq = self.read_gt3_hour(fq, 0, 'ch4')
                tz, _, _, hz = self.read_gt3_hour(fz, 0, 'height')
                times = self.gt3_hour_times(fq, nt)
                ztimes = self.gt3_hour_times(fz, nt)
                drift, center = self.check_hourly_times(times, year, ch4)
                _, zcenter = self.check_hourly_times(ztimes, year, z)
                # --- Same model hour; small DATE shifts between runs are permitted.
                pair_diff = np.abs((times - ztimes).total_seconds().to_numpy())
                if center != zcenter or np.max(pair_diff) > 900:
                    k = int(np.argmax(pair_diff))
                    raise ValueError(f'D6 shared Z/CH4 hour mismatch: {ch4}, record={k}, CH4={times[k]}, Z={ztimes[k]}')
                print('D6 shared Z:', z, '| max CH4/Z DATE difference [s]:', np.max(pair_diff))
                if hq[34:37] != hz[34:37]:
                    raise ValueError('D6 GT3 CH4/Z vertical axes differ: ' + str(ch4))
                print('D6 GT3:', actm_dir.name, year, 'hours:', nt, 'first:', tq, 'max time deviation [s]:', np.max(np.abs(drift)), 'CH4 units:', hq[15], 'Z units:', hz[15])
                it = self.nearest_gt3_hours(times, df.dateTime)
                # --- Closest Gaussian latitude and cyclic longitude, without Nx128 arrays.
                iy = np.searchsorted(-lat, -df.latitude.to_numpy()).clip(1, 63)
                iy -= (np.abs(df.latitude.to_numpy()-lat[iy-1]) <= np.abs(df.latitude.to_numpy()-lat[iy])).astype(int)
                ix = (np.floor((df.longitude.to_numpy()%360)/(360/128)+0.5).astype(int)) % 128
                groups = pd.DataFrame({'it': it, 'iy': iy, 'ix': ix}, index=df.index)
                for t, rows in tqdm(groups.groupby('it', sort=True), desc=actm_dir.name+' '+str(year), unit='hour'):
                    tq1, q, qfill, qhead = self.read_gt3_hour(fq, int(t), 'ch4')
                    tz1, h, hfill, hhead = self.read_gt3_hour(fz, int(t), 'height')
                    if pd.Timestamp(tq1) != times[int(t)] or pd.Timestamp(tz1) != ztimes[int(t)]:
                        raise ValueError(f'D6 GT3 time mismatch: {ch4}, record={t}, CH4={tq1}, Z={tz1}')
                    if qhead[15] != hq[15] or hhead[15] != hz[15] or qhead[34:37] != hq[34:37] or hhead[34:37] != hz[34:37]:
                        raise ValueError('D6 GT3 units/vertical axis changed: ' + str(ch4))
                    # --- Vectorized sampling of all receptors in this hour.
                    hp = h[rows.ix.to_numpy(), rows.iy.to_numpy(), :]
                    qp = q[rows.ix.to_numpy(), rows.iy.to_numpy(), :]
                    if not np.isfinite(hp).all() or np.any(hp == hfill):
                        raise ValueError(f'D6 invalid GT3 height profile: {z}, record={t}')
                    k = np.abs(hp-df.loc[rows.index, 'altitude'].to_numpy()[:, None]).argmin(axis=1)
                    sampled = qp[np.arange(len(rows)), k]
                    if not np.isfinite(sampled).all() or np.any(sampled == qfill):
                        raise ValueError(f'D6 invalid GT3 CH4 sample: {ch4}, record={t}')
                    # --- ACTM inv1 may carry a legacy kg/kg label despite ppb-valued data.
                    # --- Do not guess a mass-to-mole conversion; check sampled magnitudes below.
                    values[rows.index.to_numpy()] = sampled
        if not np.isfinite(values).all() or np.any(values < 0) or np.median(values) < 100 or np.median(values) > 10000:
            raise ValueError('D6 sampled CH4 not consistent with ppb: ' + str(actm_dir))
        result['ch4_a'] = values
        return result

    def validate_csv_directories(self, generate=True):
        records = self.receptor_files()
        observations = {sid: self.get_obs_df(org) for sid, apr, pst, org in records}
        # --- Process all missing receptor CSVs together, once per model run.
        for column, directory in ((1, self.prior_hourly), (2, self.post_hourly)):
            pending = []
            for record in records:
                sid, path = record[0], record[column]
                if path.exists():
                    self.validate_receptor_csv(path, observations[sid])
                    print('D6 receptor CSV: SKIP existing validated GT3 sample:', path)
                elif not generate:
                    raise FileNotFoundError('D6 missing receptor CSV: ' + str(path))
                else:
                    pending.append((sid, path))
            if not pending:
                continue
            frames = [observations[sid].assign(_d6_sid=sid) for sid, path in pending]
            combined = pd.concat(frames, ignore_index=True)
            print('D6 sampling GT3:', directory, '| receptors:', len(pending), '| records:', len(combined))
            sampled = self.get_model_df(combined, directory)
            for sid, path in pending:
                df = sampled.loc[sampled._d6_sid == sid].drop(columns='_d6_sid')
                tmp = path.with_suffix('.csv.tmp')
                try:
                    df.to_csv(tmp, index=False, float_format='%.4f')
                    self.validate_receptor_csv(tmp, observations[sid])
                    tmp.replace(path)
                finally:
                    if tmp.exists():
                        tmp.unlink()
                print('D6 receptor CSV:', path, '| records:', len(df))
        return records

    def validate_all(self, check_sink=True, check_receptors=True):
        n4 = self.nc_module()
        for name, path in self.inputs().items():
            if name not in ('sink_prior', 'sink_post') and not name.endswith('_dir'):
                self.must_exist(path)
        self.validate_monthly_conc()
        for sink, source in ((self.sink_prior, self.prior_loss_dir), (self.sink_post, self.post_loss_dir)):
            if not sink.exists():
                for year in range(self.start_year, self.end_year + 1):
                    self.must_exist(source / str(year) / 'z.gt3')
        receptors = self.validate_csv_directories() if check_receptors else []
        for name, path, required_period in [
            ('D1 full prior', self.prior_full, [(y, m) for y in range(1998, 2027) for m in range(1, 13)]),
            ('D5 posterior', self.post_flux, [(y, m) for y in range(1999, 2026) for m in range(1, 13)]),
        ]:
            with n4.Dataset(path) as nc:
                actual = self.month_keys(nc)
                self.match_months(actual, required_period, name, exact=True)
        if check_sink:
            for label, path in [('prior', self.sink_prior), ('post', self.sink_post)]:
                self.read_sink(path, label)  # checks complete months and text schema
        return receptors

    # ------------------------------------------------------------
    # --- Flux products: t1 total and category from current D5 NetCDF
    def write_flux(self):
        n4 = self.nc_module()
        names = self.names()
        self.output.mkdir(parents=True, exist_ok=True)
        need_categories = ['biofuels', 'biomass', 'freshwaters', 'coal', 'geological',
                           'livestock', 'ocean', 'oilgasind', 'rice', 'termites',
                           'waste', 'wetlands']
        with n4.Dataset(self.prior_full) as apr, n4.Dataset(self.post_flux) as pst:
            am = self.match_months(self.month_keys(apr), self.months, 'full prior')
            pm = self.match_months(self.month_keys(pst), self.months, 'posterior')
            required = ['flux_ch4_prior', 'flux_ch4_prior_soil0', 'flux_ch4_soils']
            required += ['flux_ch4_' + v for v in need_categories]
            for key in required:
                if key not in apr.variables:
                    raise ValueError('D6 missing D1 flux variable: ' + key)
            if 'flux_ch4_post' not in pst.variables:
                raise ValueError('D6 missing D5 variable flux_ch4_post')
            a_lat = np.asarray(apr.variables['lat'][:])
            a_lon = np.asarray(apr.variables['lon'][:])
            p_lat = np.asarray(pst.variables['lat'][:])
            p_lon = np.asarray(pst.variables['lon'][:])
            if (len(a_lat), len(a_lon)) != (180, 360) or not np.allclose(a_lat, p_lat) or not np.allclose(a_lon, p_lon):
                raise ValueError('D6 D1/D5 1-degree grid mismatch')
            # --- Diagnostics in kg-CH4/m2/s and Tg-CH4 per month
            area = 6371000.0**2 * np.deg2rad(1.0) * (np.sin(np.deg2rad(a_lat + 0.5)) - np.sin(np.deg2rad(a_lat - 0.5)))
            area = area[:, None]
            diag = []
            spatial_net = np.zeros((len(a_lat), len(a_lon)))
            spatial_abs = np.zeros_like(spatial_net)
            spatial_count = np.zeros_like(spatial_net, dtype=int)
            out_total = names['total']
            out_cat = names['category']
            tmp_total = out_total.with_suffix('.nc.tmp')
            tmp_cat = out_cat.with_suffix('.nc.tmp')
            try:
                with n4.Dataset(tmp_total, 'w', format='NETCDF4') as tot, \
                     n4.Dataset(tmp_cat, 'w', format='NETCDF4') as cat:
                    self.meta(tot, 'Total prior and posterior methane flux')
                    self.meta(cat, 'Prior and posterior methane flux categories')
                    times = self.time_values()
                    for output in (tot, cat):
                        self.add_time(output, times)
                        self.add_grid(output, a_lat, a_lon)
                    v_apr = self.add_flux(tot, 'fch4_prior')
                    v_post = self.add_flux(tot, 'fch4_post')
                    all_names = ['total'] + need_categories + ['soils']
                    cat_vars = {}
                    for label in all_names:
                        for scenario in ('prior', 'post'):
                            out_label = 'biofuel' if label == 'biofuels' else label
                            cat_vars[(label, scenario)] = self.add_flux(cat, 'fch4_' + out_label + '_' + scenario)
                    for it, (ia, ip) in enumerate(zip(am, pm)):
                        month_s = calendar.monthrange(*self.months[it])[1] * 86400.0
                        scalar = month_s * 1000.0
                        fprior = np.asarray(apr.variables['flux_ch4_prior'][ia, :, :], dtype=np.float64)
                        fzero = np.asarray(apr.variables['flux_ch4_prior_soil0'][ia, :, :], dtype=np.float64)
                        soils = np.asarray(apr.variables['flux_ch4_soils'][ia, :, :], dtype=np.float64)
                        fpost = np.asarray(pst.variables['flux_ch4_post'][ip, :, :], dtype=np.float64)
                        if not (np.isfinite(fprior).all() and np.isfinite(fzero).all() and
                                np.isfinite(soils).all() and np.isfinite(fpost).all()):
                            raise ValueError('D6 nonfinite flux at ' + str(self.months[it]))
                        if not np.allclose(fprior, fzero + soils, atol=3.e-12, rtol=1.e-6):
                            raise ValueError('D6 D1 prior = soil0 + soils fails: ' + str(self.months[it]))
                        fapr_mon = (fprior * scalar).astype('f4')
                        fpost_mon = (fpost * scalar).astype('f4')
                        v_apr[it] = fapr_mon
                        v_post[it] = fpost_mon
                        cat_vars[('total', 'prior')][it] = fapr_mon
                        cat_vars[('total', 'post')][it] = fpost_mon
                        cat_vars[('soils', 'prior')][it] = (soils * scalar).astype('f4')
                        cat_vars[('soils', 'post')][it] = (soils * scalar).astype('f4')
                        raw = [np.asarray(apr.variables['flux_ch4_' + name][ia, :, :], dtype=np.float64)
                               for name in need_categories]
                        nonsoil_prior = np.sum(raw, axis=0)
                        # In the original t1, category proportions refer to PRIOR without soils.
                        # Check the prior category budget before redistribution.
                        if not np.allclose(nonsoil_prior, fzero, rtol=1.e-5, atol=5.e-12):
                            raise ValueError('D6 nonsoil category budget mismatch: ' + str(self.months[it]))
                        nonsoil_post = fpost - soils
                        mask = np.abs(fzero) > 1.e-15
                        bad = (~mask) & (np.abs(nonsoil_post) > 1.e-15)
                        # --- Original t1: zero category flux where prior is zero
                        ratio = np.divide(nonsoil_post, fzero, out=np.zeros_like(fzero), where=mask)
                        unallocated = np.where(~mask, nonsoil_post, 0.0)
                        mass = unallocated * area * month_s / 1.e9
                        spatial_net += mass
                        spatial_abs += np.abs(mass)
                        spatial_count += bad
                        residual = nonsoil_post - nonsoil_prior * ratio
                        residual_mass = residual * area * month_s / 1.e9
                        year, month = self.months[it]
                        n_bad = int(bad.sum())
                        net_tg = float(mass.sum())
                        abs_tg = float(np.abs(mass).sum())
                        min_post = float(nonsoil_post[bad].min()) if n_bad else np.nan
                        max_post = float(nonsoil_post[bad].max()) if n_bad else np.nan
                        diag.append([year, month, int((~mask).sum()), n_bad, min_post, max_post, net_tg, abs_tg, float(residual_mass.sum()), float(np.abs(residual_mass).sum())])
                        if n_bad:
                            print(f'D6 WARNING: {year}-{month:02d} | zero PRIOR cells with POST: {n_bad} | unallocated net: {net_tg:.6e} Tg | abs: {abs_tg:.6e} Tg')
                        for name, arr in zip(need_categories, raw):
                            cat_vars[(name, 'prior')][it] = (arr * scalar).astype('f4')
                            cat_vars[(name, 'post')][it] = (arr * ratio * scalar).astype('f4')
                        if (it + 1) % 12 == 0:
                            print('D6 flux:', self.months[it][0], 'complete')
                    cat.category_allocation = 'Posterior nonsoil categories use prior proportions; zero where absolute nonsoil prior <= 1e-15 kg-CH4/m2/s. Total posterior and soil flux are unchanged.'
                    cat.category_allocation_diagnostics = 'See d6_flux_imbalance_monthly.csv, d6_flux_imbalance_yearly.csv and d6_flux_imbalance_grid.csv in the output directory.'
                    cat.category_allocation_unallocated_abs_Tg = float(spatial_abs.sum())
                tmp_total.replace(out_total)
                tmp_cat.replace(out_cat)
            finally:
                for path in (tmp_total, tmp_cat):
                    if path.exists():
                        path.unlink()
        # --- Monthly, annual and spatial allocation diagnostics
        cols = ['year', 'month', 'zero_prior_cells', 'bad_cells', 'post_min_kg_m2_s', 'post_max_kg_m2_s', 'unallocated_net_Tg', 'unallocated_abs_Tg', 'residual_net_Tg', 'residual_abs_Tg']
        df = pd.DataFrame(diag, columns=cols)
        df.to_csv(self.output / 'd6_flux_imbalance_monthly.csv', index=False, float_format='%.10e')
        df_y = df.groupby('year')[['bad_cells', 'unallocated_net_Tg', 'unallocated_abs_Tg', 'residual_net_Tg', 'residual_abs_Tg']].sum()
        df_y = df_y.rename(columns={'bad_cells': 'bad_cell_months'})
        df_y.to_csv(self.output / 'd6_flux_imbalance_yearly.csv', float_format='%.10e')
        lon2d, lat2d = np.meshgrid(a_lon, a_lat)
        df_g = pd.DataFrame({'lat': lat2d.ravel(), 'lon': lon2d.ravel(), 'bad_months': spatial_count.ravel(), 'unallocated_net_Tg': spatial_net.ravel(), 'unallocated_abs_Tg': spatial_abs.ravel()})
        df_g.to_csv(self.output / 'd6_flux_imbalance_grid.csv', index=False, float_format='%.10e')
        print('D6 annual category allocation diagnostics [Tg CH4/year]:')
        print(df_y.to_string(float_format=lambda x: f'{x:.6e}'))
        # --- Optional map, without making matplotlib a submission dependency
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(10, 4.5))
            field = np.ma.masked_where(spatial_abs <= 0, spatial_abs)
            im = ax.pcolormesh(a_lon, a_lat, field, shading='auto', cmap='magma')
            fig.colorbar(im, ax=ax, label='Unallocated absolute CH4 [Tg, 2000-2024]')
            ax.set_xlabel('Longitude')
            ax.set_ylabel('Latitude')
            ax.set_title('D6 unallocated posterior flux')
            fig.savefig(self.output / 'd6_flux_imbalance_map.png', dpi=200, bbox_inches='tight')
            plt.close(fig)
        except Exception as e:
            print('D6 WARNING: imbalance map not written:', e)
        print('D6 created:', out_total)
        print('D6 created:', out_cat)

    # ------------------------------------------------------------
    # --- Sink product: t3_ch4_sink.f90 (GT3 -> text) and t3_write_nc_sink (text -> NC)
    # --- Original text blocks are T, SH, NH, TR, ST (NOT ST, TR).
    @staticmethod
    def sink_columns():
        return ['year', 'month'] + [f'{react}_{region}' for region in
            ('tot', 'SH', 'NH', 'tropo', 'strat') for react in ('OH', 'Cl', 'O1D')]

    @staticmethod
    def sink_header():
        return ['year', 'month'] + [prefix + '_' + name for prefix in ('T', 'SH', 'NH', 'TR', 'ST')
                                     for name in ('loh', 'lcl', 'lod')]

    def read_sink(self, path, label):
        df = pd.read_csv(self.must_exist(path), sep=r'\s+', header=0)
        expected = self.sink_header()
        if list(df.columns) != expected:
            raise ValueError('D6 unexpected sink_' + label + ' header in ' + str(path) +
                             '; expected ' + ' '.join(expected) + '; got ' + ' '.join(df.columns))
        df.columns = self.sink_columns()
        df = df.apply(pd.to_numeric, errors='raise')
        if ((df['year'] % 1) != 0).any() or not df['month'].between(1, 12).all():
            raise ValueError('D6 invalid sink year/month: ' + str(path))
        df['year'] = df.year.astype(int)
        df['month'] = df.month.astype(int)
        df = df.loc[(df.year >= self.start_year) & (df.year <= self.end_year)].copy()
        df.index = pd.MultiIndex.from_frame(df[['year', 'month']])
        self.match_months(df.index.tolist(), self.months, 'sink_' + label, exact=True)
        if not np.isfinite(df.to_numpy(dtype=float)).all():
            raise ValueError('D6 nonfinite sink data: ' + str(path))
        # 4 decimal places in original Fortran output. Rounding can introduce 0.0001 Tg difference.
        for spec in ('OH', 'Cl', 'O1D'):
            total = df[spec + '_tot'].to_numpy()
            shnh = (df[spec + '_SH'] + df[spec + '_NH']).to_numpy()
            trst = (df[spec + '_tropo'] + df[spec + '_strat']).to_numpy()
            if not np.allclose(total, shnh, rtol=0, atol=0.00025):
                raise ValueError('D6 sink SH+NH budget mismatch for ' + spec + ': ' + str(path))
            if not np.allclose(total, trst, rtol=0, atol=0.00025):
                raise ValueError('D6 sink TR+ST budget mismatch for ' + spec + ': ' + str(path))
        return df

    # --- Read one monthly GT3 field at a time (UR4, big endian).
    @staticmethod
    def read_gt3(path, quantity='loss'):
        from scipy.io import FortranFile, FortranEOFError
        with FortranFile(str(path), 'r', header_dtype='>u4') as gt3:
            while True:
                try:
                    header = gt3.read_record('S16')
                except FortranEOFError:
                    break
                h = [x.decode('ascii').strip() for x in header]
                if len(h) != 64 or h[37] != 'UR4':
                    raise ValueError('D6 invalid GT3 UR4 header: ' + str(path))
                starts = [int(h[29 + 3*k]) for k in range(3)]
                ends = [int(h[30 + 3*k]) for k in range(3)]
                if starts != [1, 1, 1] or ends != [128, 64, 67]:
                    raise ValueError('D6 unexpected GT3 dimensions: ' + str(path))
                raw = h[26].replace(' ', '')
                if len(raw) not in (8, 10, 12, 14) or not raw.isdigit():
                    raise ValueError('D6 unsupported DATE header: ' + repr(h[26]) + ' in ' + str(path))
                stamp = datetime.strptime(raw.ljust(14, '0'), '%Y%m%d%H%M%S')
                units = h[15].lower().replace(' ', '').replace('^', '').replace('*', '').replace('|', '').replace(chr(34), '')
                valid = {'height': ('m', 'meter', 'metre'), 'loss': ('cm-3s-1', '1/cm3/s', 'molec/cm3/s', 'molecules/cm3/s', 'molecule/cm3/s', 'moleccm-3s-1', 'moleculescm-3s-1', 'moleculecm-3s-1', 'molec/cm3s', 'molecules/cm3s')}
                if units not in valid[quantity]:
                    raise ValueError('D6 unconfirmed GT3 units: ' + repr(h[15]) + ' in ' + str(path))
                data = gt3.read_reals(dtype='>f4')
                if data.size != 128*64*67 or not np.isfinite(data).all():
                    raise ValueError('D6 invalid GT3 field: ' + str(path))
                try:
                    fill = float(h[38])
                except ValueError:
                    fill = None
                if fill is not None and np.any(data == fill):
                    raise ValueError('D6 GT3 missing values: ' + str(path))
                yield stamp, data.reshape((128, 64, 67), order='F')

    @staticmethod
    def read_grz(path):
        # GRZ has one GT3 record, not 12 monthly records.
        from scipy.io import FortranFile
        with FortranFile(str(path), 'r', header_dtype='>u4') as gt3:
            header = gt3.read_record('S16')
            h = [x.decode('ascii').strip() for x in header]
            if len(h) != 64 or h[37] != 'UR4':
                raise ValueError('D6 invalid surface height GT3: ' + str(path))
            if ([int(h[29 + 3 * k]) for k in range(3)] != [1, 1, 1] or
                    [int(h[30 + 3 * k]) for k in range(3)] != [128, 64, 1]):
                raise ValueError('D6 GRZ dimensions mismatch: ' + str(path))
            units = h[15].lower().replace(' ', '').replace('^', '').replace('*', '').replace('|', '').replace(chr(34), '')
            if units not in ('m', 'meter', 'metre'):
                raise ValueError('D6 GRZ units must be meters: ' + str(path))
            grz = gt3.read_reals('>f4')
            if grz.size != 128 * 64 or not np.isfinite(grz).all():
                raise ValueError('D6 GRZ invalid data: ' + str(path))
            return grz.reshape((128, 64), order='F').astype('f8')

    @staticmethod
    def compute_sink_month(z, losses, grz, area, ndays):
        """Return 5x3 matrix: T/SH/NH/TR/ST x OH/Cl/O1D, Tg CH4/month."""
        if z.shape != (128, 64, 67) or grz.shape != (128, 64):
            raise ValueError('D6 sink grid mismatch')
        if np.any(z[:, :, 0] < grz) or np.any(np.diff(z, axis=2) <= 0):
            raise ValueError('D6 sink invalid height levels or below-surface z')
        dz = np.empty((128, 64, 66), dtype='f8')
        dz[:, :, 0] = 0.5 * (z[:, :, 0] + z[:, :, 1]) - grz
        dz[:, :, 1:] = 0.5 * (z[:, :, 2:] - z[:, :, :-2])
        if np.any(dz <= 0):
            raise ValueError('D6 sink nonpositive layer thickness')
        out = np.empty((5, 3), dtype='f8')
        factor = 86400.0 * ndays * 1.e6 / 6.02214179e23 * 16.0 * 1.e-12
        volume = dz * area[np.newaxis, :, np.newaxis]
        for sp, rate in enumerate(losses):
            if rate.shape != (128, 64, 67) or not np.isfinite(rate).all() :
                raise ValueError('D6 loss rate invalid')
            weighted = rate[:, :, :66] * volume
            # Standard GGLA64: north at j=0..31; south at j=32..63.
            total = weighted.sum(dtype='f8')
            sh = weighted[:, 32:, :].sum(dtype='f8')
            nh = weighted[:, :32, :].sum(dtype='f8')
            tr = weighted[:, :, :30].sum(dtype='f8')
            st = weighted[:, :, 30:].sum(dtype='f8')
            if abs(total - sh - nh) > 1.e-9 * max(abs(total), abs(sh)+abs(nh), abs(tr)+abs(st), 1.e-30):
                raise ValueError('D6 sink SH/NH mass mismatch')
            if abs(total - tr - st) > 1.e-9 * max(abs(total), abs(sh)+abs(nh), abs(tr)+abs(st), 1.e-30):
                raise ValueError('D6 sink TR/ST mass mismatch')
            out[:, sp] = np.array((total, sh, nh, tr, st)) * factor
        return out

    def ensure_sink_file(self, label):
        """Only generate a missing sink file, never replace an existing one."""
        out = self.sink_prior if label == 'prior' else self.sink_post
        if out is None:
            raise ValueError('D6 set CH4_D6_PRIOR_M_DIR to the matching PRIOR monthly ACTM directory')
        if out.exists():
            self.read_sink(out, label)
            print('D6 SINK:', label, 'SKIP existing validated file:', out)
            return
        source = self.prior_loss_dir if label == 'prior' else self.post_loss_dir
        print('D6 SINK:', label, 'MISSING:', out)
        print('D6 SINK:', label, 'calculating 2000-2024 (300 months) from monthly GT3:', source)
        self.must_exist(self.grz)
        if not source.is_dir():
            raise FileNotFoundError('D6 missing GT3 sink directory: ' + str(source))
        # The Fortran source uses Legendre-Gauss weights and R=6371 km.
        weights = np.polynomial.legendre.leggauss(64)[1]
        area = 2.0 * np.pi * (6371.0e3 ** 2) / 128.0 * weights
        grz = self.read_grz(self.grz)
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix('.txt.tmp')
        try:
            with open(tmp, 'w') as f:
                f.write(' '.join(self.sink_header()) + '\n')
                for year in range(self.start_year, self.end_year + 1):
                    ydir = source / str(year)
                    losses = [self.must_exist(ydir / (sp + '_' + self.model + '.gt3'))
                              for sp in ('loh', 'lcl', 'lod')]
                    ziter = self.read_gt3(self.must_exist(ydir / 'z.gt3'), quantity='height')
                    liter = [self.read_gt3(p, quantity='loss') for p in losses]
                    from itertools import zip_longest
                    from tqdm import tqdm
                    count = 0
                    with tqdm(total=12, desc=f'D6 SINK {label.upper()} {year} [{year-self.start_year+1}/{self.end_year-self.start_year+1}]', unit='month', dynamic_ncols=True) as pbar:
                        for month, records in enumerate(zip_longest(ziter, *liter), 1):
                            if month > 12 or any(r is None for r in records):
                                raise ValueError('D6 expected exactly 12 monthly GT3 records: ' + str(ydir))
                            if any((r[0].year, r[0].month) != (year, month) for r in records):
                                raise ValueError('D6 monthly GT3 time mismatch: ' + str((year, month)) + ' in ' + str(ydir))
                            z = records[0][1].astype('f8')
                            rates = [r[1] for r in records[1:]]
                            ndays = calendar.monthrange(year, month)[1]
                            vals = self.compute_sink_month(z, rates, grz, area, ndays).ravel()
                            f.write(f'{year:7d} {month:2d} ' + ' '.join(f'{v:.4f}' for v in vals) + '\n')
                            count += 1
                            pbar.update(1)
                    if count != 12:
                        raise ValueError('D6 incomplete monthly year: ' + str(ydir))
            # A failed validation must not replace the existing file.
            self.read_sink(tmp, label)
            if out.exists():
                raise FileExistsError('D6 SINK refuses to overwrite: ' + str(out))
            tmp.replace(out)
            print('D6 SINK:', label, 'CREATED:', out)
        finally:
            if tmp.exists():
                tmp.unlink()

    def write_sink(self):
        n4 = self.nc_module()
        prior = self.read_sink(self.sink_prior, 'prior')
        post = self.read_sink(self.sink_post, 'post')
        out = self.names()['sink']
        self.output.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix('.nc.tmp')
        try:
            with n4.Dataset(tmp, 'w', format='NETCDF4') as nc:
                self.meta(nc, 'Prior and posterior methane chemical sinks')
                self.add_time(nc, self.time_values())
                for scenario, source in (('prior', prior), ('post', post)):
                    for region in ('tot', 'SH', 'NH', 'strat'):
                        for react in ('OH', 'Cl', 'O1D'):
                            key = f'{react}_{region}'
                            v = nc.createVariable(f'{react}_{region}_loss_{scenario}', 'f4', ('time',))
                            v.units = 'Tg-CH4/month'
                            v[:] = source[key].to_numpy(dtype='f4')
            tmp.replace(out)
        finally:
            if tmp.exists():
                tmp.unlink()
        print('D6 created:', out)

    # ------------------------------------------------------------
    # --- Concentration: t4, 3D fields with Ps and temperature, 300 months
    def monthly_conc_paths(self, year):
        directory = self.post_monthly / str(year)
        return [self.must_exist(directory / f'ch4_{self.model}.gt3'), self.must_exist(directory / 'ps.gt3'), self.must_exist(directory / 't.gt3')]

    # --- Monthly UR4 reader: CH4/T have 67 levels, PS has one level.
    @staticmethod
    def read_monthly_field(path, quantity, headers_only=False):
        import struct
        nz = 1 if quantity == 'ps' else 67
        nbytes = 128 * 64 * nz * 4
        rec_size = 1040 + nbytes
        nt = 12
        if path.stat().st_size != nt * rec_size:
            raise ValueError(f'D6 expected {nt} complete {quantity} GT3 records: {path}, bytes={path.stat().st_size}, expected={nt*rec_size}')
        with open(path, 'rb') as f:
            def marker(expected):
                raw = f.read(4)
                if len(raw) != 4 or struct.unpack('>I', raw)[0] != expected:
                    raise ValueError(f'D6 invalid GT3 marker: {path}, record={it+1}')
            for it in range(nt):
                marker(1024)
                raw = f.read(1024)
                marker(1024)
                h = [raw[k:k+16].decode('ascii').strip() for k in range(0, 1024, 16)]
                starts = [int(h[29+3*k]) for k in range(3)]
                ends = [int(h[30+3*k]) for k in range(3)]
                if h[37] != 'UR4' or h[28] != 'GLON128' or h[31] != 'GGLA64' or starts != [1, 1, 1] or ends != [128, 64, nz]:
                    raise ValueError(f'D6 unexpected GT3 grid/format: {path}, {h[28:38]}')
                raw_date = h[26].replace(' ', '')
                if len(raw_date) not in (8, 10, 12, 14) or not raw_date.isdigit():
                    raise ValueError(f'D6 invalid GT3 DATE: {path}, {h[26]}')
                stamp = datetime.strptime(raw_date.ljust(14, '0'), '%Y%m%d%H%M%S')
                units = h[15].lower().replace(' ', '')
                allowed = {'ch4': ('ppb', 'ppbv', 'nmol/mol', 'kg/kg'), 'ps': ('pa', 'pascal', 'pascals', 'hpa', 'mb', 'mbar', 'millibar', 'millibars'), 'temperature': ('k', 'kelvin', 'kelvins'), 'height': ('m', 'meter', 'metre', 'meters', 'metres')}
                if units not in allowed[quantity]:
                    raise ValueError(f'D6 unsupported {quantity} units: {path}, {h[15]}')
                marker(nbytes)
                field = None
                if headers_only:
                    f.seek(nbytes, 1)
                else:
                    raw = f.read(nbytes)
                    if len(raw) != nbytes:
                        raise ValueError('D6 truncated GT3: ' + str(path))
                    field = np.frombuffer(raw, dtype='>f4').reshape((nz, 64, 128)).astype('f4')
                    try:
                        fill = float(h[38])
                    except ValueError:
                        fill = np.nan
                    if not np.isfinite(field).all() or np.any(field == fill):
                        raise ValueError(f'D6 invalid GT3 values: {path}, record={it+1}')
                    if quantity == 'ch4' and (np.any(field < 0) or not 100 <= np.median(field) <= 10000):
                        raise ValueError(f'D6 monthly CH4 values not consistent with ppb: {path}, record={it+1}')
                    if quantity == 'ps':
                        field = field[0] * (1.0 if units in ('pa', 'pascal', 'pascals') else 100.0)
                        if np.any(field <= 0) or not 10000 <= np.median(field) <= 120000:
                            raise ValueError(f'D6 invalid monthly surface pressure: {path}, record={it+1}')
                    if quantity == 'temperature' and (np.any(field <= 0) or not 100 <= np.median(field) <= 400):
                        raise ValueError(f'D6 invalid monthly temperature: {path}, record={it+1}')
                marker(nbytes)
                yield stamp, field, h

    # ------------------------------------------------------------
    # --- Shared meteorology: hourly Z/PS/T only.
    def shared_met_path(self, year, quantity):
        names = {'height': 'z.gt3', 'ps': 'ps.gt3', 'temperature': 't.gt3'}
        return self.must_exist(self.shared_met_dir / str(year) / names[quantity])

    @staticmethod
    def check_hourly_times(times, year, path):
        nt = (366 if calendar.isleap(year) else 365) * 24
        nominal = pd.date_range(datetime(year, 1, 1), periods=nt, freq='h')
        if len(times) != nt:
            raise ValueError(f'D6 invalid hourly time count: {path}, {len(times)} != {nt}')
        offset = (times - nominal).total_seconds().to_numpy()
        center = 1800 if abs(np.median(offset)-1800) < abs(np.median(offset)) else 0
        drift = offset - center
        if np.any(np.diff(times.asi8) <= 0) or np.max(np.abs(drift)) > 900:
            raise ValueError(f'D6 GT3 irregular hourly coverage: {path}; max deviation={np.max(np.abs(drift)):.0f} s')
        return drift, center

    def monthly_conc_records(self, year, headers_only=False):
        from itertools import zip_longest
        paths = self.monthly_conc_paths(year)
        streams = [self.read_monthly_field(paths[0], 'ch4', headers_only), self.read_monthly_field(paths[1], 'ps', headers_only), self.read_monthly_field(paths[2], 'temperature', headers_only)]
        for month, records in enumerate(zip_longest(*streams), 1):
            if month > 12 or any(r is None for r in records):
                raise ValueError(f'D6 incomplete monthly CH4/PS/T: {year}')
            if any((r[0].year, r[0].month) != (year, month) for r in records):
                raise ValueError(f'D6 monthly CH4/PS/T time mismatch: {year}-{month:02d}, {[r[0] for r in records]}')
            if records[0][2][34:37] != records[2][2][34:37]:
                raise ValueError(f'D6 monthly CH4/T vertical axes differ: {year}-{month:02d}')
            yield records

    def validate_monthly_conc(self):
        axis = None
        for year in range(self.start_year, self.end_year + 1):
            for records in self.monthly_conc_records(year, headers_only=True):
                current = records[0][2][34:37]
                if axis is None:
                    axis = current
                if current != axis:
                    raise ValueError(f'D6 monthly vertical axis changed: {year}, {current}')
        print('D6 monthly CH4/PS/T GT3 coverage: PASS; vertical axis:', axis)
        return axis[0]

    def write_conc(self):
        n4 = self.nc_module()
        out = self.names()['conc']
        self.output.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix('.nc.tmp')
        lat, lon = self.receptor_grid()
        axis = self.validate_monthly_conc()
        # GT3 headers identify the vertical axis, but do not contain its eta values.
        # Optional native eta coordinates: plain text with 67 values in GT3 order.
        level_file = os.environ.get('CH4_D6_LEVEL_FILE')
        vals = np.arange(1, 68, dtype='f4')
        if level_file:
            vals = np.loadtxt(self.must_exist(level_file), dtype='f4').ravel()
            if len(vals) != 67 or not np.isfinite(vals).all() or not (np.all(np.diff(vals) > 0) or np.all(np.diff(vals) < 0)):
                raise ValueError('D6 expected 67 finite monotonic native vertical coordinates')
        else:
            print('D6 WARNING: level is native model level index 1..67, not physical eta; set CH4_D6_LEVEL_FILE for actual eta values')
        try:
            with n4.Dataset(tmp, 'w', format='NETCDF4') as nc:
                self.meta(nc, '3D atmospheric methane concentration, pressure, temperature')
                self.add_time(nc, self.time_values())
                for name, data, units in [('level', vals, '1'), ('latitude', lat, 'degrees_north'), ('longitude', lon, 'degrees_east')]:
                    nc.createDimension(name, len(data))
                    var = nc.createVariable(name, 'f4', (name,))
                    var.units = units
                    var[:] = data
                nc.variables['level'].long_name = 'Native sigma-pressure coordinate' if level_file else 'Native model level index (1-based)'
                nc.variables['level'].gt3_axis = axis
                vch4 = nc.createVariable('ch4_conc', 'f4', ('time', 'level', 'latitude', 'longitude'), zlib=True, complevel=1, chunksizes=(1, 1, 64, 128))
                vps = nc.createVariable('Ps', 'f4', ('time', 'latitude', 'longitude'), zlib=True, complevel=1, chunksizes=(1, 64, 128))
                vt = nc.createVariable('temperature', 'f4', ('time', 'level', 'latitude', 'longitude'), zlib=True, complevel=1, chunksizes=(1, 1, 64, 128))
                vch4.units = 'ppb'
                vch4.comment = 'ACTM inv1 values retained as ppb; legacy kg/kg header accepted only with ppb-range sanity check'
                vps.units = 'Pa'
                vt.units = 'K'
                n = 0
                for year in range(self.start_year, self.end_year + 1):
                    for records in self.monthly_conc_records(year):
                        vch4[n] = records[0][1]
                        vps[n] = records[1][1]
                        vt[n] = records[2][1]
                        n += 1
                    print('D6 3D GT3:', year, 'complete')
                if n != len(self.months):
                    raise ValueError(f'D6 3D incomplete output: {n} months')
            tmp.replace(out)
        finally:
            if tmp.exists():
                tmp.unlink()
        print('D6 created:', out)

    # ------------------------------------------------------------
    # --- Receptor comparisons: t5, strict receptor ID / observation-time alignment
    def write_comparisons(self, receptors):
        n4 = self.nc_module()
        for sid, prior_path, post_path, orig_path in receptors:
            obs = self.get_obs_df(orig_path)
            apr = self.validate_receptor_csv(prior_path, obs)
            pst = self.validate_receptor_csv(post_path, obs)
            path = self.output / f'{self.prefix}{sid}_comp_GMB_SURF_OH_{self.suffix}.nc'
            tmp = path.with_suffix('.nc.tmp')
            try:
                with n4.Dataset(tmp, 'w', format='NETCDF4') as nc:
                    self.meta(nc, 'Receptor CH4 concentration comparison, ' + sid)
                    dates = [d.to_pydatetime() for d in apr.dateTime]
                    hours = n4.date2num(dates, 'hours since 1970-01-01 00:00:00', 'gregorian')
                    self.add_time(nc, hours)
                    for label, arr in [('comp_prior', apr.ch4_a), ('comp_post', pst.ch4_a)]:
                        var = nc.createVariable(label, 'f4', ('time',))
                        var.units = 'ppb'
                        var[:] = arr.to_numpy(dtype=np.float32)
                tmp.replace(path)
            finally:
                if tmp.exists():
                    tmp.unlink()
            print('D6 created receptor:', path, '| records:', len(apr))

    # ------------------------------------------------------------
    def run_comparisons(self, dry_run=False):
        if dry_run:
            for sid, apr, pst, org in self.receptor_files():
                print('D6 receptor:', sid, 'PRIOR:', apr, 'POST:', pst)
            return
        receptors = self.validate_csv_directories()
        print('D6 receptor comparisons:', len(receptors))
        self.output.mkdir(parents=True, exist_ok=True)
        self.write_comparisons(receptors)
        print('D6 COMPARISONS: PASS')

    def run_sink(self, dry_run=False):
        print('D6 monthly sink:', self.case)
        print('PRIOR:', self.prior_loss_dir, '->', self.sink_prior)
        print('POST:', self.post_loss_dir, '->', self.sink_post)
        if dry_run:
            return
        self.ensure_sink_file('prior')
        self.ensure_sink_file('post')
        self.write_sink()

    def run(self, dry_run=False, core_only=False):
        self.paths_report()
        if dry_run:
            print('D6 DRY-RUN: no files written')
            return
        print('D6 checking all input files and strict 2000-2024 coverage...')
        # First check the other submission inputs, so we do not perform an
        # expensive GT3 sink integration only to discover missing ACTM data.
        receptors = self.validate_all(check_sink=False, check_receptors=not core_only)
        self.ensure_sink_file('prior')
        self.ensure_sink_file('post')
        self.read_sink(self.sink_prior, 'prior')
        self.read_sink(self.sink_post, 'post')
        print('D6 input completeness: PASS')
        self.write_flux()
        self.write_sink()
        self.write_conc()
        if core_only:
            print('D6 CORE: PASS; receptor comparisons NOT PROCESSED')
            return
        self.write_comparisons(receptors)
        print('D6 SUBMISSION: PASS; output period 2000-2024, 300 months')


def run_stage(case='CYC', dry_run=False):
    previous = os.environ.get('GCP_CASE')
    os.environ['GCP_CASE'] = str(case).upper()
    try:
        Submit(case=case).run(dry_run=dry_run)
    finally:
        if previous is None:
            os.environ.pop('GCP_CASE', None)
        else:
            os.environ['GCP_CASE'] = previous


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case', choices=('CYC', 'INCA'), default='CYC')
    p.add_argument('--dry-run', action='store_true')
    modes = p.add_mutually_exclusive_group()
    modes.add_argument('--sink-only', action='store_true')
    modes.add_argument('--core-only', action='store_true')
    modes.add_argument('--comparisons-only', action='store_true')
    args = p.parse_args()
    if args.sink_only:
        os.environ['GCP_CASE'] = args.case
        Submit(case=args.case).run_sink(args.dry_run)
    elif args.core_only or args.comparisons_only:
        os.environ['GCP_CASE'] = args.case
        obj = Submit(case=args.case)
        if args.core_only:
            obj.run(args.dry_run, core_only=True)
        else:
            obj.run_comparisons(args.dry_run)
    else:
        run_stage(args.case, args.dry_run)
