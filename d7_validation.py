# -*- coding: utf-8 -*-
"""D7: surface, HIPPO and growth rate validation. D6 NC is authoritative for POST monthly CH4."""
import os
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.colors as mcolors

RUNS = {
    'CYC': {'APR_M': 'CH4_t42l67_CYC_apr_M_261125', 'POST_M': 'CH4_t42l67_CYC_pst_M_261123', 'APR_H': 'CH4_t42l67_CYC_apr_H_261119', 'POST_H': 'CH4_t42l67_CYC_pst_H_261124'},
    'INCA': {'APR_M': 'CH4_t42l67_INCA_apr_M_261129', 'POST_M': 'CH4_t42l67_INCA_pst_M_261127', 'APR_H': 'CH4_t42l67_INCA_apr_H_261119', 'POST_H': 'CH4_t42l67_INCA_pst_H_261128'},
}
SITES = ('ALT', 'MLO', 'SPO')
LAT = np.rad2deg(np.arcsin(np.polynomial.legendre.leggauss(64)[0][::-1]))
LON = np.arange(128) * 360. / 128
NBYTES = 128 * 64 * 67 * 4
RECSIZE = NBYTES + 1040


def grid_index(lat, lon):
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    if not np.isfinite(lat).all() or not np.isfinite(lon).all() or np.any(np.abs(lat) > 90):
        raise ValueError('D7 invalid coordinates')
    iy = np.abs(lat[:, None] - LAT).argmin(axis=1)
    ix = np.abs((lon[:, None] - LON + 180) % 360 - 180).argmin(axis=1)
    return iy, ix


class GT3:
    """Memory map complete UR4 records; allow an incomplete trailing write."""
    def __init__(self, path, quantity):
        self.path = Path(path)
        self.quantity = quantity
        self.raw = None

    def __enter__(self):
        n, rem = divmod(self.path.stat().st_size, RECSIZE)
        if not n:
            raise ValueError('D7 no complete GT3 record: ' + str(self.path))
        if rem:
            print('D7 ignoring incomplete GT3 tail:', self.path, rem)
        self.raw = np.memmap(self.path, mode='r', dtype='u1')
        try:
            for off, val in [(0, 1024), (1028, 1024), (1032, NBYTES), (1036 + NBYTES, NBYTES)]:
                marks = np.ndarray((n,), dtype='>u4', buffer=self.raw, offset=off, strides=(RECSIZE,))
                if not np.all(marks == val):
                    raise ValueError('D7 invalid GT3 markers: ' + str(self.path))
            heads = np.ndarray((n, 64), dtype='S16', buffer=self.raw, offset=4, strides=(RECSIZE, 16))
            for k, val in [(28, 'GLON128'), (31, 'GGLA64'), (37, 'UR4'), (29, '1'), (30, '128'), (32, '1'), (33, '64'), (35, '1'), (36, '67')]:
                if not np.all(np.char.strip(heads[:, k]) == val.encode()):
                    raise ValueError('D7 unexpected GT3 grid: ' + str(self.path))
            for k in (15, 34, 38):
                if not np.all(heads[:, k] == heads[0, k]):
                    raise ValueError('D7 changing GT3 metadata: ' + str(self.path))
            self.axis = heads[0, 34].decode().strip()
            self.units = heads[0, 15].decode().strip().lower().replace(' ', '')
            allowed = ('ppb', 'ppbv', 'nmol/mol', 'kg/kg') if self.quantity == 'ch4' else ('m', 'meter', 'metre', 'meters', 'metres')
            if self.units not in allowed:
                raise ValueError('D7 unknown GT3 units: ' + str(self.path) + ' ' + self.units)
            try:
                self.fill = float(heads[0, 38])
            except ValueError:
                self.fill = np.nan
            dates = np.char.replace(np.char.strip(heads[:, 26]), b' ', b'').astype('U')
            if any(len(d) not in (8, 10, 12, 14) or not d.isdigit() for d in dates):
                raise ValueError('D7 invalid GT3 DATE header: ' + str(self.path))
            self.times = pd.DatetimeIndex(pd.to_datetime([d.ljust(14, '0') for d in dates], format='%Y%m%d%H%M%S', errors='raise')).as_unit('ns')
            if self.times.has_duplicates or not self.times.is_monotonic_increasing:
                raise ValueError('D7 invalid GT3 dates: ' + str(self.path))
            self.data = np.ndarray((n, 67, 64, 128), dtype='>f4', buffer=self.raw, offset=1036, strides=(RECSIZE, 64*128*4, 128*4, 4))
        except Exception:
            self.__exit__(None, None, None)
            raise
        return self

    def __exit__(self, *args):
        self.data = None
        self.raw = None

    def values(self, t, iy, ix, profiles=False):
        # --- t, iy, ix are paired vectors, not a Cartesian product.
        a = np.array(self.data[t, :, iy, ix] if profiles else self.data[t, 0, iy, ix], dtype=float)
        if not np.isfinite(a).all() or np.any(a == self.fill):
            raise ValueError('D7 missing sampled GT3 values: ' + str(self.path))
        if self.quantity == 'ch4' and (np.any(a <= 0) or not 100 < np.median(a) < 10000):
            raise ValueError('D7 CH4 is not in ppb range: ' + str(self.path))
        return a


def read_obs_file(path, kind='processed', altitude=np.nan):
    path = Path(path)
    if kind == 'nies':
        df = pd.read_csv(path, header=None, names=['year', 'month', 'day', 'hour', 'value'])
    elif kind == 'wdcgg_raw':
        names = None
        with path.open(encoding='utf8') as f:
            for line in f:
                if '# site_wdcgg_id st_year' in line:
                    names = line.lstrip('# ').split()
                    break
        if names is None:
            raise ValueError('D7 missing WDCGG header: ' + str(path))
        df = pd.read_csv(path, sep=r'\s+', comment='#', names=names)
        df = df.rename(columns={c: c[3:] for c in df if c.startswith('st_')})
    elif kind == 'obspack_raw':
        df = pd.read_csv(path, sep=r'\s+', comment='#')
        df['value'] = pd.to_numeric(df['value'], errors='coerce') * 1.e9
    else:
        with path.open(encoding='utf-8-sig') as f:
            header = next((line for line in f if line.strip() and not line.lstrip().startswith('#')), '')
        df = pd.read_csv(path, sep='\t' if '\t' in header else r'\s+', comment='#', encoding='utf-8-sig')
        df.columns = df.columns.str.strip()
    if 'minute' not in df:
        df['minute'] = 0
    if 'second' not in df:
        df['second'] = 0
    if 'altitude' not in df:
        df['altitude'] = altitude
    for col in ('year', 'month', 'day', 'hour', 'minute', 'second', 'value', 'altitude', 'latitude', 'longitude'):
        if col in df:
            df[col] = pd.to_numeric(df[col], errors='coerce')
    df['dateTime'] = pd.to_datetime(df[['year', 'month', 'day', 'hour', 'minute', 'second']], errors='coerce')
    df = df[df.hour.between(0, 23) & df.minute.between(0, 59) & df.second.between(0, 59)]
    df = df[df.value.between(100, 10000) & df.dateTime.notna()].copy()
    df['altitude'] = df.altitude.where(df.altitude > -999, altitude)
    return df.rename(columns={'value': 'OBS'})


class ModelReader:
    def __init__(self, case=None, root=None, years=None):
        if root is None:
            from _set_case import SetCase
            setup = SetCase()
            root = setup.project_root
            case = case or setup.hcase
            self.obs_dir = Path(setup.val_obs_dir)
            self.inventory = Path(setup.val_sts)
            self.obspack_dir = Path(setup.obspack_dir)
            self.wdcgg_dir = Path(setup.wdcgg_dir)
        else:
            self.obs_dir = Path(root) / 'validation/o_post_val'
            self.inventory = self.obs_dir / '_vall_all.csv'
            self.obspack_dir = self.obs_dir
            self.wdcgg_dir = self.obs_dir
        self.case = str(case or os.getenv('GCP_CASE', 'INCA')).upper()
        if self.case not in RUNS:
            raise ValueError('D7 invalid case: ' + self.case)
        self.root = Path(root)
        self.years = years or (int(os.getenv('CH4_D7_START_YEAR', '2000')), int(os.getenv('CH4_D7_END_YEAR', '2024')))
        if not 1999 <= self.years[0] <= self.years[1] <= 2025:
            raise ValueError('D7 supported years: 1999–2025')
        self.months = pd.date_range(f'{self.years[0]}-01-01', f'{self.years[1]}-12-01', freq='MS', name='dateTime')
        self.output = self.root / 'results2025' / self.case / 'diagnostics/d7'
        self.output.mkdir(parents=True, exist_ok=True)
        suffix = 'Transcom' if self.case == 'CYC' else 'INCA'
        self.nc = self.root / 'results2025' / self.case / 'nc_out' / f'MIROC4-ACTM_CH4conc_GMB_SURF_OH_{suffix}.nc'
        self.nc = Path(os.getenv('CH4_D7_POST_NC', str(self.nc)))
        self.dirs = {key: Path(os.getenv('CH4_D6_' + ('PRIOR' if key.startswith('APR') else 'POST') + '_' + key[-1] + '_DIR', str(self.root / 'trout_MIROC' / name))) for key, name in RUNS[self.case].items()}
        self.shared_z = Path(os.getenv('CH4_D6_SHARED_MET_DIR', str(self.root / 'trout_MIROC' / RUNS['CYC']['APR_H'])))
        self.obs_dir = Path(os.getenv('CH4_D7_OBS_DIR', str(self.obs_dir)))
        self.inventory = Path(os.getenv('CH4_D7_STATIONS', str(self.inventory)))
        self._fixed = None
        self._axes = {}

    def stations(self, fixed=False):
        # --- The prepared validation inventory is authoritative for filenames and metadata.
        df = pd.read_csv(self.inventory)
        required = {'site_id', 'f_name', 'lat', 'lon', 'alt', 'project', 'type', 'freq', 'ratio', 'start', 'stop'}
        if not required <= set(df):
            raise ValueError('D7 missing station inventory columns: ' + str(required - set(df)))
        df['site_id'] = df.site_id.astype('string').str.strip().str.upper()
        df['type'] = df.type.astype('string').str.strip().str.lower()
        df['project'] = df.project.astype('string').str.strip().str.lower()
        df['f_name'] = df.f_name.astype('string').str.strip()
        df = df[df.project.str.match(r'^(surface|tower)-(insitu|flask|pfp)$', na=False)].copy()
        if fixed:
            df = df[df.site_id.isin(SITES)].copy()
        kinds = os.getenv('CH4_D7_STATION_TYPES', '').strip().lower()
        if kinds:
            df = df[df.type.isin([x.strip() for x in kinds.split(',')])].copy()
        for c in ('lat', 'lon', 'alt', 'ratio'):
            df[c] = pd.to_numeric(df[c], errors='coerce')
        df = df[df.lat.between(-90, 90) & df.lon.between(-360, 360) & df.alt.between(-500, 11000)].dropna(subset=['f_name', 'site_id'])
        # --- Normalize frequencies; blank frequency is valid for irregular flask/PFP data.
        aliases = {'hour': 'hourly', 'day': 'daily', 'month': 'monthly', 'minute': 'minute', 'minutely': 'minute', 'second': 'second', 'seconds': 'second', 'event': 'event', 'hourly': 'hourly', 'daily': 'daily', 'monthly': 'monthly'}
        freq = df.freq.fillna('').astype(str).str.strip().str.lower()
        df['freq'] = freq.map(aliases)
        irregular = freq.eq('') & df.project.str.endswith(('-flask', '-pfp'))
        df.loc[irregular, 'freq'] = 'event'
        df = df[df.freq.notna()].copy()
        # --- Ratio is the inventory's existing coverage indicator, not a monthly sample count.
        # --- Keep the prepared catalogue by default; optionally require a minimum ratio.
        min_ratio = float(os.getenv('CH4_D7_MIN_RATIO', '0.0'))
        if not np.isfinite(min_ratio) or min_ratio < 0:
            raise ValueError('D7 invalid CH4_D7_MIN_RATIO')
        df = df[np.isfinite(df.ratio) & df.ratio.ge(min_ratio)].copy()
        # --- ISO dates can include mixed timezone offsets; compare coverage in UTC.
        df['start'] = pd.to_datetime(df.start, format='mixed', errors='coerce', utc=True)
        df['stop'] = pd.to_datetime(df.stop, format='mixed', errors='coerce', utc=True)
        start = self.months[0].tz_localize('UTC')
        stop = (self.months[-1] + pd.offsets.MonthBegin(1)).tz_localize('UTC')
        df = df[df.start.notna() & df.stop.notna() & df.start.le(df.stop) & df.start.lt(stop) & df.stop.ge(start)].copy()
        df['overlap_days'] = (df.stop.clip(upper=stop) - df.start.clip(lower=start)).dt.total_seconds() / 86400.
        # --- Rank duplicate site records by overlap, ratio, then time resolution.
        df['freq_rank'] = df.freq.map({'second': 6, 'minute': 5, 'hourly': 4, 'daily': 3, 'event': 2, 'monthly': 1})
        df = df.sort_values(['site_id', 'overlap_days', 'ratio', 'freq_rank', 'f_name'], ascending=[True, False, False, False, True]).drop_duplicates('f_name').reset_index(drop=True)
        if df.empty:
            raise ValueError('D7 no eligible fixed stations in ' + str(self.inventory))
        print('D7 catalogue:', self.inventory, '| candidates:', len(df), '| min ratio:', min_ratio)
        return df

    def observation(self, row):
        path = self.obs_dir / row.f_name
        if not path.is_file():
            print('D7 missing observation:', path)
            return None
        kind = 'nies' if row.type == 'nies' else 'processed'
        try:
            df = read_obs_file(path, kind, row.alt)
        except pd.errors.EmptyDataError:
            print('D7 empty observation:', path)
            return None
        # --- Processed files are already in ppb. Preserve their calendar timestamps.
        # --- Average samples within their actual month (hourly/daily/event/monthly).
        df = df.drop_duplicates(subset=['dateTime', 'OBS', 'altitude'])
        df = df.set_index('dateTime')[['OBS', 'altitude']].resample('MS').mean().reindex(self.months)
        return df

    def require_post_nc(self):
        if not 2000 <= self.years[0] <= self.years[1] <= 2024:
            raise ValueError('D7 POST validation requires years within D6 coverage: 2000–2024')
        if not self.nc.is_file() or self.nc.stat().st_size == 0:
            raise FileNotFoundError('D7 required D6 POST NetCDF missing/empty: ' + str(self.nc))

    def nc_surface(self, iy, ix, profiles=False):
        self.require_post_nc()
        with xr.open_dataset(self.nc) as ds:
            if ds.attrs.get('chemistry') != self.case:
                raise ValueError('D7 wrong/missing D6 chemistry: ' + str(self.nc))
            da = ds['ch4_conc']
            if da.dims != ('time', 'level', 'latitude', 'longitude') or da.attrs.get('units') != 'ppb':
                raise ValueError('D7 invalid D6 CH4 dimensions/units: ' + str(self.nc))
            if ds.sizes['level'] != 67 or not np.allclose(ds.latitude, LAT, atol=1.e-4) or not np.allclose(ds.longitude, LON, atol=1.e-4):
                raise ValueError('D7 invalid D6 grid: ' + str(self.nc))
            self._axes['NC'] = ds.level.attrs.get('gt3_axis')
            dates = pd.DatetimeIndex(pd.to_datetime(ds.time.values)).to_period('M').to_timestamp()
            expected = pd.date_range('2000-01-01', '2024-12-01', freq='MS')
            if not dates.equals(expected):
                raise ValueError('D7 D6 NC must contain exactly 300 monthly records: ' + str(self.nc))
            # --- Read each level-0 field once; for height-aware sampling use profiles.
            take = np.flatnonzero(dates.isin(self.months))
            values = []
            for t in take:
                if profiles:
                    a = np.asarray(da.isel(time=t).values[:, iy, ix].T, dtype=float)
                else:
                    a = np.asarray(da.isel(time=t, level=0).values[iy, ix], dtype=float)
                if not np.isfinite(a).all() or np.any(a <= 0) or not 100 < np.median(a) < 10000:
                    raise ValueError('D7 invalid NC CH4 sample: ' + str(dates[t]))
                values.append(a)
        print('D7 POST source: D6', self.nc)
        shape = (0, len(iy), 67) if profiles else (0, len(iy))
        return dates[take], np.stack(values) if values else np.empty(shape)

    def monthly_gt3(self, run, year, iy, ix, profiles=False, quantity='ch4'):
        if run == 'POST' and quantity == 'ch4':
            raise ValueError('D7 POST monthly CH4 must be read from D6 NetCDF, not GT3')
        filename = 'ch4_inv1.gt3' if quantity == 'ch4' else 'z.gt3'
        path = self.dirs[run + '_M'] / str(year) / filename
        if not path.is_file() or path.stat().st_size < RECSIZE:
            print('D7 missing/empty monthly GT3:', path)
            return None, None
        with GT3(path, quantity) as g:
            self._axes[run, year, quantity] = g.axis
            dates = g.times.to_period('M').to_timestamp()
            if len(dates) > 12 or dates.has_duplicates or np.any(dates.year != year):
                raise ValueError('D7 not monthly GT3: ' + str(path))
            vals = np.stack([g.values(np.full(len(iy), t), iy, ix, profiles) for t in range(len(dates))])
        return dates, vals

    def monthly_samples(self, stations, run, height=False, obs_alt=None):
        iy, ix = grid_index(stations.lat, stations.lon)
        shape = (len(self.months), len(stations), 67) if height else (len(self.months), len(stations))
        values = np.full(shape, np.nan)
        source = np.full(len(self.months), 'missing', dtype=object)
        if run == 'POST':
            dates, a = self.nc_surface(iy, ix, height)
            if not dates.equals(self.months):
                raise ValueError('D7 D6 POST NetCDF does not cover all requested months')
            values[:] = a
            source[:] = 'D6_NC'
        elif run == 'APR':
            for year in range(self.years[0], self.years[1] + 1):
                wanted = self.months[self.months.year == year]
                dates, a = self.monthly_gt3(run, year, iy, ix, height)
                if dates is not None:
                    common = dates.intersection(wanted)
                    values[self.months.get_indexer(common)] = a[dates.get_indexer(common)]
                    source[self.months.get_indexer(common)] = 'GT3_M'
        else:
            raise ValueError('D7 unsupported monthly run: ' + str(run))
        if height:
            sampled = np.full(shape[:2], np.nan)
            alt = stations.alt.to_numpy(float)
            for year in range(self.years[0], self.years[1] + 1):
                wanted = self.months[(self.months.year == year) & (source != 'missing')]
                if not len(wanted):
                    continue
                dates, z = self.monthly_gt3(run, year, iy, ix, True, 'height')
                if dates is None:
                    print('D7 height sampling unavailable:', run, year)
                    continue
                for stamp in dates.intersection(wanted):
                    q = values[self.months.get_loc(stamp)]
                    zz = z[dates.get_loc(stamp)]
                    idx = self.months.get_loc(stamp)
                    axis = self._axes.get('NC') if source[idx] == 'D6_NC' else self._axes.get((run, year, 'ch4'))
                    if axis and axis != self._axes[run, year, 'height']:
                        raise ValueError('D7 monthly CH4/Z vertical grid mismatch: ' + str(stamp))
                    target = alt if obs_alt is None else np.where(np.isfinite(obs_alt[idx]), obs_alt[idx], alt)
                    k = np.abs(zz - target[:, None]).argmin(axis=1)
                    sampled[idx] = q[np.arange(len(alt)), k]
            source[~np.isfinite(sampled).any(axis=1) & (source != 'missing')] = 'missing_Z'
            values = sampled
        print('D7', run, 'monthly sources:', pd.Series(source).value_counts().to_dict())
        return values, source

    def surface_pairs(self, fixed=False, height=False):
        self.require_post_nc()
        if fixed and not height and self._fixed is not None:
            return self._fixed.copy()
        stations = self.stations(fixed)
        observations = []
        keep = []
        # --- Select one actual data series per site for V1/V4; keep all valid V2 records.
        # --- If a top-ranked record is missing or empty, try the next catalogue entry.
        selected_sites = set()
        for i, row in stations.iterrows():
            if fixed and row.site_id in selected_sites:
                continue
            obs = self.observation(row)
            if obs is not None and obs.OBS.notna().any():
                keep.append(i)
                observations.append(obs)
                selected_sites.add(row.site_id)
                print('D7 OBS:', row.site_id, row.f_name, '| freq:', row.freq, '| ratio:', row.ratio, '| start:', row.start, '| stop:', row.stop, '| months:', int(obs.OBS.notna().sum()))
        stations = stations.loc[keep].reset_index(drop=True)
        if stations.empty:
            raise ValueError('D7 no station observations in requested period')
        if fixed:
            missing = set(SITES) - selected_sites
            if missing:
                print('D7 missing eligible observations for:', ', '.join(sorted(missing)))
        obs_alt = np.column_stack([df.altitude.to_numpy() for df in observations]) if height else None
        apr, sa = self.monthly_samples(stations, 'APR', height, obs_alt)
        post, sp = self.monthly_samples(stations, 'POST', height, obs_alt)
        frames = []
        for i, row in stations.iterrows():
            df = observations[i].copy()
            df['APR'], df['POST'] = apr[:, i], post[:, i]
            df['APR_source'], df['POST_source'] = sa, sp
            df['site_id'], df['f_name'] = row.site_id, row.f_name
            df['lat'], df['lon'], df['alt'] = row.lat, row.lon, row.alt
            df['freq'], df['ratio'], df['start'], df['stop'] = row.freq, row.ratio, row.start, row.stop
            frames.append(df.reset_index())
        result = pd.concat(frames, ignore_index=True)
        if fixed and not height:
            self._fixed = result.copy()
        return result

    def hourly_samples(self, obs, run):
        result = np.full(len(obs), np.nan)
        obs = obs.reset_index(drop=True)
        for year, df in obs.groupby(obs.dateTime.dt.year):
            qpath = self.dirs[run + '_H'] / str(year) / 'ch4_inv1.gt3'
            zpath = self.shared_z / str(year) / 'z.gt3'
            if not qpath.is_file() or qpath.stat().st_size < RECSIZE:
                print('D7 missing hourly CH4:', qpath)
                continue
            if not zpath.is_file():
                raise FileNotFoundError(zpath)
            with GT3(qpath, 'ch4') as q, GT3(zpath, 'height') as z:
                if q.axis != z.axis:
                    raise ValueError('D7 CH4/Z vertical grid mismatch')
                # --- Pair by closest actual timestamp; allow small model DATE shifts.
                for g in (q, z):
                    g.times = g.times.as_unit('ns')
                    if np.any(g.times.year != year) or np.any((g.times[1:] - g.times[:-1]) < pd.Timedelta(minutes=30)):
                        raise ValueError('D7 invalid hourly GT3 dates: ' + str(g.path))
                ti = q.times.get_indexer(pd.DatetimeIndex(df.dateTime).as_unit('ns'), method='nearest', tolerance=pd.Timedelta(minutes=30))
                valid = ti >= 0
                zi = np.full(len(df), -1, dtype=int)
                zi[valid] = z.times.get_indexer(q.times[ti[valid]], method='nearest', tolerance=pd.Timedelta(minutes=15))
                if np.any(valid & (zi < 0)):
                    raise ValueError('D7 missing shared Z hour: ' + str(zpath))
                iy, ix = grid_index(df.latitude, df.longitude)
                # --- Group by hour for locality; never read whole 3-D fields.
                for t in np.unique(ti[valid]):
                    ii = np.flatnonzero(ti == t)
                    hp = z.values(zi[ii], iy[ii], ix[ii], True)
                    qp = q.values(ti[ii], iy[ii], ix[ii], True)
                    k = np.abs(hp - df.altitude.to_numpy()[ii, None]).argmin(axis=1)
                    result[df.index.to_numpy()[ii]] = qp[np.arange(len(ii)), k]
            print('D7 hourly', run, year, 'matched:', np.isfinite(result[df.index]).sum(), '/', len(df))
        return result

    def savefig(self, fig, name):
        fig.savefig(self.output / name, dpi=300, bbox_inches='tight')
        plt.close(fig)
        print('D7 created:', self.output / name)


def cached_pairs(reader, name, columns, monthly=False):
    path = reader.output / name
    if not path.is_file() or path.stat().st_size == 0:
        return None
    data = pd.read_csv(path, parse_dates=['dateTime'])
    required = set(columns) | {'dateTime', 'OBS', 'APR', 'POST'}
    if not required <= set(data):
        raise ValueError('D7 invalid cache columns: ' + str(path) + '; remove CSV to rebuild')
    if data.dateTime.isna().any():
        raise ValueError('D7 invalid cache dates: ' + str(path))
    if monthly:
        if set(data.dateTime.unique()) != set(reader.months.to_numpy()):
            raise ValueError('D7 cache period mismatch: ' + str(path) + '; remove CSV to rebuild')
        if not data.POST_source.isin(['D6_NC', 'missing_Z']).all() or (data.POST.notna() & data.POST_source.ne('D6_NC')).any():
            raise ValueError('D7 cache POST must originate from D6 NC: ' + str(path))
    print('D7 cached pairs, plotting without model input:', path)
    return data


def obs_outlier_threshold():
    threshold = float(os.getenv('CH4_D7_OBS_DIFF_THRESHOLD', '100.0'))
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError('D7 observation outlier threshold must be finite and >=0')
    return threshold


def filter_obs_outliers(data, threshold=None, report=None):
    # --- Fit observations only, independently for each station/data series.
    # --- Preserve calendar gaps and the original unfiltered monthly cache.
    threshold = obs_outlier_threshold() if threshold is None else float(threshold)
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError('D7 observation outlier threshold must be finite and >=0')
    result = data.copy().reset_index(drop=True)
    audit = []
    skipped = 0
    if threshold > 0:
        for (site, name), df in result.groupby(['site_id', 'f_name'], sort=False):
            obs = pd.to_numeric(df.OBS, errors='coerce')
            valid = np.isfinite(obs.to_numpy(dtype=float))
            if valid.sum() < 12:
                skipped += 1
                continue
            dates = pd.DatetimeIndex(pd.to_datetime(df.loc[valid, 'dateTime'], errors='raise'))
            month = dates.year.to_numpy(dtype=float) * 12 + dates.month.to_numpy(dtype=float) - 1
            if len(np.unique(month)) != len(month):
                raise ValueError('D7 duplicate observation months: ' + str(name))
            t = (month - month.mean()) / 120.0
            phase = 2.0 * np.pi * (month % 12) / 12.0
            design = np.column_stack([np.ones(len(month)), t, t ** 2, t ** 3, np.sin(phase), np.cos(phase)])
            if np.linalg.matrix_rank(design) < design.shape[1]:
                skipped += 1
                continue
            values = obs.loc[valid].to_numpy(dtype=float)
            initial = np.linalg.lstsq(design, values, rcond=None)[0]
            fit = least_squares(lambda coef: design @ coef - values, initial, loss='huber', f_scale=threshold)
            if not fit.success or not np.isfinite(fit.x).all():
                raise RuntimeError('D7 Huber fit failed: ' + str(name))
            fitted = design @ fit.x
            residual = values - fitted
            bad = np.abs(residual) > threshold
            indices = df.index[valid]
            for j in np.flatnonzero(bad):
                audit.append(dict(site_id=site, f_name=name, dateTime=dates[j], OBS=values[j], fitted=fitted[j], residual=residual[j], threshold=threshold))
            result.loc[indices[bad], ['OBS', 'APR', 'POST']] = np.nan
            if bad.any():
                print('D7 OBS outliers:', site, name, '| dropped months:', int(bad.sum()))
    audit = pd.DataFrame(audit, columns=['site_id', 'f_name', 'dateTime', 'OBS', 'fitted', 'residual', 'threshold'])
    if report is not None:
        audit.to_csv(report, index=False)
    print('D7 OBS Huber:', threshold, 'ppb | dropped months:', len(audit), '| insufficient/rank-deficient series:', skipped)
    return result


def surface_cache(reader, fixed=False):
    name = 'v1_3sites_monthly.csv' if fixed else 'v2_all_surf_monthly.csv'
    data = cached_pairs(reader, name, ['site_id', 'f_name', 'lat', 'lon', 'alt', 'POST_source'], monthly=True)
    if data is None:
        data = reader.surface_pairs(fixed=fixed, height=not fixed)
        data.to_csv(reader.output / name, index=False)
    report = reader.output / ('v1_3sites_obs_outliers.csv' if fixed else 'v2_all_surf_obs_outliers.csv')
    return filter_obs_outliers(data, report=report)


def stat_legend(ax, data, metric='SD', loc='best'):
    handles, labels = ax.get_legend_handles_labels()
    labels = [f'{label} ({stats(data.OBS, data[label])[metric]:.2f})' if label in ('APR', 'POST') else label for label in labels]
    ax.legend(handles, labels, loc=loc, fontsize=8, title=metric + (' (ppb)' if metric in ('SD', 'RMSE', 'Bias') else ''), title_fontsize=8)


def stats(obs, mod):
    obs, mod = np.asarray(obs, float), np.asarray(mod, float)
    valid = np.isfinite(obs) & np.isfinite(mod)
    obs, mod = obs[valid], mod[valid]
    if not len(obs):
        return dict(N=0, R=np.nan, Bias=np.nan, SD=np.nan, RMSE=np.nan, Slope=np.nan)
    diff = mod - obs
    r = np.corrcoef(obs, mod)[0, 1] if len(obs) > 1 and np.std(obs) > 0 and np.std(mod) > 0 else np.nan
    x = obs - obs.mean()
    slope = np.dot(x, mod - mod.mean()) / np.dot(x, x) if len(obs) > 1 and np.dot(x, x) > 0 else np.nan
    return dict(N=len(obs), R=r, Bias=diff.mean(), SD=diff.std(ddof=0) if len(obs) > 1 else np.nan, RMSE=np.sqrt(np.mean(diff**2)), Slope=slope)


def common_pairs(df):
    return df.dropna(subset=['OBS', 'APR', 'POST']).copy()


# ========================================================
# --- v1_check_3sites
class Check3Sites:
    def __init__(self, reader=None, case=None, run=True):
        self.reader = reader or ModelReader(case)
        if run:
            self.run()

    def run(self):
        data = surface_cache(self.reader, fixed=True)
        fig, axs = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
        annual, stat_rows = [], []
        for ax, site in zip(axs, ('ALT', 'MLO', 'SPO')):
            df = data[data.site_id == site].set_index('dateTime')
            pair = common_pairs(df)
            ax.set_title(site, loc='left')
            ax.set_ylabel('CH₄ (ppb)')
            ax.grid(linestyle=':', alpha=.35)
            if df.empty:
                ax.text(.5, .5, 'No observations', transform=ax.transAxes, ha='center')
                continue
            for col, color, marker in [('OBS', 'k', None), ('APR', 'blue', 's'), ('POST', 'red', 'o')]:
                ax.plot(df.index, df[col], color=color, lw=1, marker=marker, ms=2, label=col)
            labels = []
            for run in ('APR', 'POST'):
                stat = stats(pair.OBS, pair[run])
                stat_rows.append(dict(site_id=site, run=run, **stat))
                labels.append(f'{run}: R={stat["R"]:.3f}, Bias={stat["Bias"]:.2f}, SD={stat["SD"]:.2f}, N={stat["N"]}')
            ax.text(.02, .97, '\n'.join(labels), transform=ax.transAxes, va='top', fontsize=8, bbox=dict(facecolor='white', alpha=.85, edgecolor='none'))
            if len(pair):
                yr = pair.groupby(pair.index.year)[['OBS', 'APR', 'POST']].mean()
                yr['n_months'] = pair.groupby(pair.index.year).size()
                yr['d_APR'] = yr.APR - yr.OBS
                yr['d_POST'] = yr.POST - yr.OBS
                yr['site_id'] = site
                yr.index.name = 'Year'
                annual.append(yr.reset_index())
                print('\n', site, '\n', yr.to_string(float_format=lambda x: f'{x:.2f}'))
        axs[0].legend(loc='lower right')
        axs[-1].xaxis.set_major_locator(mdates.YearLocator(2))
        axs[-1].xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
        axs[-1].set_xlim(self.reader.months[0], self.reader.months[-1] + pd.offsets.MonthEnd(1))
        fig.suptitle(self.reader.case + ' | Surface CH₄ | first model level')
        fig.tight_layout()
        self.reader.savefig(fig, 'val1_check_3sites.png')
        pd.DataFrame(stat_rows).to_csv(self.reader.output / 'v1_3sites_stats.csv', index=False)
        if annual:
            pd.concat(annual).to_csv(self.reader.output / 'v1_3sites_annual.csv', index=False)
        return data


# ========================================================
# --- v2_check_all_surf
class CheckAllSurf:
    def __init__(self, reader=None, case=None, run=True, min_months=None):
        self.reader = reader or ModelReader(case)
        self.min_months = int(os.getenv('CH4_D7_MIN_MONTHS', '12')) if min_months is None else int(min_months)
        if self.min_months < 2:
            raise ValueError('D7 min_months must be >=2')
        if run:
            self.run()

    def run(self):
        data = surface_cache(self.reader)
        rows = []
        for name, df in data.groupby('f_name', sort=True):
            pair = common_pairs(df)
            if len(pair) < self.min_months:
                print('D7 V2 insufficient common months:', name, len(pair))
                continue
            row = pair.iloc[0]
            for run in ('APR', 'POST'):
                rows.append(dict(site_id=row.site_id, f_name=name, lat=row.lat, lon=row.lon, alt=row.alt, run=run, **stats(pair.OBS, pair[run])))
        result = pd.DataFrame(rows, columns=['site_id', 'f_name', 'lat', 'lon', 'alt', 'run', 'N', 'R', 'Bias', 'SD', 'RMSE', 'Slope'])
        result.to_csv(self.reader.output / 'v2_all_surf_stats.csv', index=False)
        if result.empty:
            print('D7 V2: no stations meet minimum common-month requirement')
            return result
        # --- One best-covered series per site for network-level summaries.
        apr = result[result.run == 'APR'].sort_values(['N', 'f_name'], ascending=[False, True]).drop_duplicates('site_id')
        representative = result[result.f_name.isin(apr.f_name)].copy()
        representative.to_csv(self.reader.output / 'v2_representative_sites.csv', index=False)
        print('D7 V2 records:', len(result)//2, '| unique sites:', len(apr))
        print(representative.groupby('run')[['R', 'Bias', 'SD', 'Slope']].mean().to_string())
        fig, axs = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
        for ax, metric in zip(axs.flat, ('Bias', 'SD', 'Slope', 'R')):
            for run, color in [('APR', 'blue'), ('POST', 'red')]:
                df = representative[representative.run == run]
                ax.scatter(df.lat, df[metric], s=24, color=color, marker='s' if run == 'APR' else '^', alpha=.75, label=f'{run} ({df[metric].mean():.2f})')
            ax.set_ylabel(metric + (' (ppb)' if metric in ('Bias', 'SD') else ''))
            ax.axhline(1 if metric == 'Slope' else 0, lw=.7, color='k')
            ax.legend(loc='best', fontsize=9, title='Mean across sites', title_fontsize=8)
            ax.grid(linestyle=':', alpha=.35)
            ax.set_xlim(-90, 90)
        for ax in axs[-1]:
            ax.set_xlabel('Latitude (degrees north)')
        fig.suptitle(self.reader.case + ' | Common-month station statistics')
        fig.tight_layout()
        self.reader.savefig(fig, 'val2_check_all_surf.png')
        # --- Monthly climatology of residuals: equal weight per representative site.
        sel = common_pairs(data[data.f_name.isin(apr.f_name)])
        sel['month'] = sel.dateTime.dt.month
        sel['APR_diff'], sel['POST_diff'] = sel.APR - sel.OBS, sel.POST - sel.OBS
        clim = sel.groupby(['site_id', 'month'])[['APR_diff', 'POST_diff']].mean().groupby('month').mean()
        clim.to_csv(self.reader.output / 'v2_seasonal_bias.csv')
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.plot(clim.index, clim.APR_diff, marker='s', color='blue', label=f'APR ({clim.APR_diff.mean():.2f})')
        ax.plot(clim.index, clim.POST_diff, marker='o', color='red', label=f'POST ({clim.POST_diff.mean():.2f})')
        ax.axhline(0, color='k', lw=.7)
        ax.set(xticks=np.arange(1, 13), xlabel='Month', ylabel='Mean site bias (ppb)', title=self.reader.case + ' | Seasonal surface bias')
        ax.grid(linestyle=':', alpha=.35)
        ax.legend(title='Mean monthly bias (ppb)')
        self.reader.savefig(fig, 'val2_seasonal_bias.png')
        return result


# ========================================================
# --- v3_check_hippo
CAMPAIGNS = [('HIPPO-1 Jan 2009', '2009-01-01', '2009-02-01'), ('HIPPO-2 Nov 2009', '2009-11-01', '2009-12-01'), ('HIPPO-3 Mar–Apr 2010', '2010-03-01', '2010-05-01'), ('HIPPO-4 Jun–Jul 2011', '2011-06-01', '2011-08-01'), ('HIPPO-5 Aug–Sep 2011', '2011-08-01', '2011-10-01')]

HIPPO_FILE = 'ch4_hip_aircraft-insitu_59_allvalid.txt'

class CheckHippo:
    def __init__(self, reader=None, case=None, run=True):
        self.reader = reader or ModelReader(case)
        if run:
            self.run()

    def get_obs(self, path, kind):
        if path.suffix.lower() == '.csv':
            df = pd.read_csv(path)
            df = df.rename(columns={'ch4_o': 'OBS', 'lat': 'latitude', 'lon': 'longitude', 'altitude(m)': 'altitude'})
            df['dateTime'] = pd.to_datetime(df.dateTime, errors='raise', utc=True).dt.tz_localize(None)
        else:
            df = read_obs_file(path, kind)
        cols = ['dateTime', 'latitude', 'longitude', 'altitude', 'OBS']
        df = df[cols].copy()
        for col in cols[1:]:
            df[col] = pd.to_numeric(df[col], errors='coerce')
        df = df[df.latitude.between(-90, 90) & df.longitude.between(-360, 360) & df.altitude.between(0, 20000) & df.OBS.between(100, 10000)].dropna()
        df = df[df.dateTime.dt.year.between(*self.reader.years)]
        df = df.sort_values('dateTime', kind='stable').reset_index(drop=True)
        return df

    def source(self):
        override = os.getenv('CH4_D7_HIPPO_OBS')
        if override:
            path = Path(override)
            kind = os.getenv('CH4_D7_HIPPO_FORMAT', 'processed' if path.suffix.lower() == '.csv' else 'obspack_raw')
        else:
            path = self.reader.obspack_dir / HIPPO_FILE
            kind = 'obspack_raw'
            if not path.is_file():
                path = self.reader.obs_dir / HIPPO_FILE
                kind = 'processed'
            elif path.resolve() == (self.reader.obs_dir / HIPPO_FILE).resolve():
                with path.open(encoding='utf8') as f:
                    kind = 'obspack_raw' if f.readline().lstrip().startswith('#') else 'processed'
        if not path.is_file():
            raise FileNotFoundError('D7 HIPPO observations: ' + str(path))
        return path, kind

    def sample(self):
        csv = self.reader.output / 'v3_hippo_pairs.csv'
        cached = cached_pairs(self.reader, csv.name, ['latitude', 'longitude', 'altitude'])
        if cached is not None:
            return cached[cached.dateTime.dt.year.between(*self.reader.years)].copy()
        path, kind = self.source()
        obs = self.get_obs(path, kind)
        if obs.empty:
            print('D7 HIPPO: no observations in selected period')
            return obs.assign(APR=np.nan, POST=np.nan)
        for run in ('APR', 'POST'):
            obs[run] = self.reader.hourly_samples(obs, run)
        obs.to_csv(csv, index=False)
        return obs

    @staticmethod
    def profile(df, bins, col):
        z = pd.cut(df.altitude / 1000., bins, labels=False, include_lowest=True)
        grouped = df.groupby(z)[col]
        center = (bins[1:] + bins[:-1]) / 2
        return grouped.mean().reindex(range(len(center))).to_numpy(), grouped.std(ddof=0).reindex(range(len(center))).to_numpy(), center

    def plot_profiles(self, df):
        bins = np.arange(0, 20.5, .5)
        years = sorted(df.dateTime.dt.year.unique())
        fig, axes = plt.subplots(1, len(years), figsize=(4*len(years), 6), sharey=True, squeeze=False)
        for ax, year in zip(axes[0], years):
            d = df[df.dateTime.dt.year == year]
            for col, color in [('OBS', 'k'), ('APR', 'blue'), ('POST', 'red')]:
                mean, sd, z = self.profile(d, bins, col)
                ax.plot(mean, z, color=color, label=col)
                ax.fill_betweenx(z, mean-sd, mean+sd, color=color, alpha=.12)
            ax.set(xlabel='CH₄ (ppb)', title=str(year), ylim=(0, 15))
            ax.grid(linestyle=':', alpha=.35)
            stat_legend(ax, d)
        axes[0, 0].set_ylabel('Altitude (km)')
        fig.suptitle(self.reader.case + ' | HIPPO annual profiles (500 m bins)')
        fig.tight_layout()
        self.reader.savefig(fig, 'val3_check_hippo_profiles_yr.png')

    def plot_campaign_profiles(self, df):
        bins = np.arange(0, 20.5, .5)
        fig, axes = plt.subplots(2, 5, figsize=(15, 8), sharey=True, squeeze=False)
        for j, (title, start, stop) in enumerate(CAMPAIGNS):
            d = df[df.dateTime.ge(start) & df.dateTime.lt(stop)].copy()
            axes[0, j].set_title(title, fontsize=9)
            for col, color in [('OBS', 'k'), ('APR', 'blue'), ('POST', 'red')]:
                mean, sd, z = self.profile(d, bins, col)
                axes[0, j].plot(mean, z, color=color, label=col)
                if col != 'OBS':
                    d['diff2'] = (d[col] - d.OBS)**2
                    sq, _, z = self.profile(d, bins, 'diff2')
                    axes[1, j].plot(np.sqrt(sq), z, color=color, label=col)
            for ax in axes[:, j]:
                ax.set_ylim(0, 15)
                ax.grid(linestyle=':', alpha=.35)
            axes[0, j].set_xlabel('CH₄ (ppb)')
            axes[1, j].set_xlabel('RMSE (ppb)')
            stat_legend(axes[0, j], d, 'SD')
            stat_legend(axes[1, j], d, 'RMSE')
        axes[0, 0].set_ylabel('Altitude (km)')
        axes[1, 0].set_ylabel('Altitude (km)')
        fig.suptitle(self.reader.case + ' | HIPPO campaign profiles and RMSE')
        fig.tight_layout()
        self.reader.savefig(fig, 'val3_check_hippo_profiles_rmse.png')

    def plot_latitude(self, df):
        bounds = np.arange(-60, 61, 10)
        cmap = plt.get_cmap('PuOr_r', len(bounds)-1)
        norm = mcolors.BoundaryNorm(bounds, cmap.N)
        fig, axes = plt.subplots(2, 5, figsize=(15, 6), sharex=True, sharey=True)
        for j, (title, start, stop) in enumerate(CAMPAIGNS):
            d = df[df.dateTime.ge(start) & df.dateTime.lt(stop)]
            axes[0, j].set_title(title, fontsize=9)
            for i, run in enumerate(('APR', 'POST')):
                ax = axes[i, j]
                ax.scatter(d.latitude, d.altitude/1000., c=d[run]-d.OBS, cmap=cmap, norm=norm, s=3, edgecolors='none', rasterized=True)
                stat = stats(d.OBS, d[run])
                ax.text(.03, .03, f'N={stat["N"]}\nBias={stat["Bias"]:.2f}\nSD={stat["SD"]:.2f}', transform=ax.transAxes, fontsize=7, bbox=dict(facecolor='white', alpha=.85, edgecolor='none'))
                ax.set(xlim=(-90, 90), ylim=(0, 15), xticks=[-90, -45, 0, 45, 90])
                ax.grid(linestyle=':', alpha=.3)
        axes[0, 0].set_ylabel('Altitude (km)')
        axes[1, 0].set_ylabel('Altitude (km)')
        for i, run in enumerate(('APR', 'POST')):
            axes[i, -1].text(1.04, .5, run, transform=axes[i, -1].transAxes, rotation=90, va='center', ha='left', fontsize=12, fontweight='bold')
        for ax in axes[1]:
            ax.set_xlabel('Latitude')
        fig.subplots_adjust(bottom=.20, right=.94, wspace=.12, hspace=.16)
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=fig.add_axes([.30, .07, .4, .025]), orientation='horizontal', extend='both')
        cb.set_label('Model − observations (ppb)')
        fig.suptitle(self.reader.case + ' | HIPPO latitude–altitude differences')
        self.reader.savefig(fig, 'val3_check_hippo_latalt.png')

    def run(self):
        data = self.sample()
        df = common_pairs(data)
        rows = []
        for title, start, stop in CAMPAIGNS:
            d = df[df.dateTime.ge(start) & df.dateTime.lt(stop)]
            for run in ('APR', 'POST'):
                rows.append(dict(campaign=title, run=run, **stats(d.OBS, d[run])))
        result = pd.DataFrame(rows)
        result.to_csv(self.reader.output / 'v3_hippo_stats.csv', index=False)
        print(result.to_string(index=False))
        if df.empty:
            print('D7 HIPPO: no common APR/POST/OBS samples')
            return result
        self.plot_profiles(df)
        self.plot_campaign_profiles(df)
        self.plot_latitude(df)
        return result


# ========================================================
# --- v4_check_GR
class CheckGR:
    def __init__(self, reader=None, case=None, run=True):
        self.reader = reader or ModelReader(case)
        if run:
            self.run()

    @staticmethod
    def growth(df):
        cols = ['OBS', 'APR', 'POST']
        df = df[cols].sort_index().asfreq('MS')
        # --- Only common observations/model months; do not bridge gaps.
        df.loc[df[cols].isna().any(axis=1), cols] = np.nan
        counts = df.OBS.resample('YS').count()
        annual = df.resample('YS').mean().where(counts.eq(12), axis=0)
        # --- Historic D7 method: centered 12-month running mean then annual means.
        smooth = df.rolling(12, center=True, min_periods=6).mean()
        smooth = smooth.where(df.notna())
        annual_smooth = smooth.resample('YS').mean().where(counts.eq(12), axis=0)
        return annual, annual.diff(), annual_smooth.diff(), counts

    def run(self):
        data = surface_cache(self.reader, fixed=True)
        df = data[data.site_id == 'MLO'].set_index('dateTime')
        if df.empty:
            raise ValueError('D7 V4 missing MLO observations')
        annual, raw, smooth, counts = self.growth(df)
        out = pd.concat([annual.add_prefix('annual_'), raw.add_prefix('GR_'), smooth.add_prefix('GR_smooth_'), counts.rename('n_months')], axis=1)
        out.index.name = 'Year'
        out.to_csv(self.reader.output / 'v4_growth_rate_MLO.csv')
        rows = []
        fig, axs = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
        for ax, label, gr in zip(axs, ('Annual mean differences', 'Centered 12-month smoothing'), (raw, smooth)):
            for col, color, marker in [('OBS', 'k', None), ('APR', 'blue', 's'), ('POST', 'red', 'o')]:
                ax.plot(gr.index, gr[col], color=color, marker=marker, ms=3, lw=1, label=col)
                if col != 'OBS':
                    rows.append(dict(method=label, run=col, **stats(gr.OBS, gr[col])))
            ax.set_title(label, loc='left')
            ax.set_ylabel('Growth rate (ppb/yr)')
            ax.grid(linestyle=':', alpha=.35)
            ax.axhline(0, color='k', lw=.6)
            stat_legend(ax, gr)
        axs[-1].xaxis.set_major_locator(mdates.YearLocator(2))
        axs[-1].xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
        fig.suptitle(self.reader.case + ' | CH₄ growth rate at MLO')
        fig.tight_layout()
        self.reader.savefig(fig, 'val4_check_GR.png')
        stat = pd.DataFrame(rows)
        stat.to_csv(self.reader.output / 'v4_growth_rate_stats.csv', index=False)
        print(stat.to_string(index=False))
        return out


# ========================================================
# --- Combined CYC / INCA surface validation (cached data only)
def plot_val2_cyc_inca(root, min_months=None, required=False):
    root = Path(root)
    min_months = int(os.getenv('CH4_D7_MIN_MONTHS', '12')) if min_months is None else int(min_months)
    if min_months < 2:
        raise ValueError('D7 min_months must be >=2')
    paths = {case: root / 'results2025' / case / 'diagnostics/d7/v2_all_surf_monthly.csv' for case in ('CYC', 'INCA')}
    missing = [str(path) for path in paths.values() if not path.is_file() or not path.stat().st_size]
    if missing:
        msg = 'D7 combined plot: missing V2 cache: ' + ', '.join(missing)
        if required:
            raise FileNotFoundError(msg)
        print(msg)
        return None
    keys = ['site_id', 'f_name', 'dateTime']
    datasets = {}
    for case, path in paths.items():
        df = pd.read_csv(path, parse_dates=['dateTime'])
        cols = set(keys + ['lat', 'OBS', 'APR', 'POST', 'POST_source'])
        if not cols <= set(df) or df.dateTime.isna().any() or df.duplicated(keys).any():
            raise ValueError('D7 invalid V2 comparison cache: ' + str(path))
        if (df.POST.notna() & df.POST_source.ne('D6_NC')).any():
            raise ValueError('D7 comparison POST must originate from D6 NC: ' + str(path))
        for col in ('lat', 'OBS', 'APR', 'POST'):
            df[col] = pd.to_numeric(df[col], errors='coerce')
        df = filter_obs_outliers(df)
        df = df.loc[np.isfinite(df[['lat', 'OBS', 'APR', 'POST']]).all(axis=1), keys + ['lat', 'OBS', 'APR', 'POST']]
        datasets[case] = df
    paired = datasets['CYC'].merge(datasets['INCA'], on=keys, suffixes=('_CYC', '_INCA'), validate='one_to_one')
    if not np.allclose(paired.OBS_CYC, paired.OBS_INCA, rtol=0, atol=1e-6) or not np.allclose(paired.lat_CYC, paired.lat_INCA, rtol=0, atol=1e-6):
        raise ValueError('D7 CYC/INCA caches disagree on observations or latitude')
    counts = paired.groupby(['site_id', 'f_name']).size().rename('N').reset_index()
    best = counts[counts.N >= min_months].sort_values(['N', 'f_name'], ascending=[False, True]).drop_duplicates('site_id')
    if best.empty:
        msg = 'D7 combined plot: no stations with sufficient common months'
        if required:
            raise ValueError(msg)
        print(msg)
        return None
    paired = paired.merge(best[['site_id', 'f_name']], on=['site_id', 'f_name'], validate='many_to_one')
    rows = []
    for (site, name), df in paired.groupby(['site_id', 'f_name']):
        for case in ('CYC', 'INCA'):
            for run in ('APR', 'POST'):
                rows.append(dict(site_id=site, f_name=name, lat=df.lat_CYC.iloc[0], case=case, run=run, **stats(df.OBS_CYC, df[run + '_' + case])))
    result = pd.DataFrame(rows)
    out = root / 'plt_dir'
    out.mkdir(parents=True, exist_ok=True)
    result.to_csv(out / 'val2_all_surf_cyc_inca_stats.csv', index=False)
    series = [('CYC', 'APR', 'lime', 's', 'Prior CYC'), ('INCA', 'APR', 'blue', 'o', 'Prior INCA'), ('CYC', 'POST', 'red', '*', 'Post CYC'), ('INCA', 'POST', 'yellow', '^', 'Post INCA')]
    metrics = [('SD', 'SD of model bias, ppb', (0, 70), 'a)'), ('R', 'Correlation coefficient', (.5, 1.1), 'b)'), ('Slope', 'Slope', (.5, 1.4), 'c)')]
    fig, axs = plt.subplots(1, 3, figsize=(16, 5.2))
    for ax, (metric, ylabel, ylim, panel) in zip(axs, metrics):
        for case, run, color, marker, label in series:
            df = result[(result.case == case) & (result.run == run)]
            ax.scatter(df.lat, df[metric], s=45, c=color, marker=marker, edgecolors='k', linewidths=.6, zorder=3, label=f'{label} ({df[metric].mean():.2f})')
        values = result[metric].dropna()
        lo, hi = ylim
        if len(values):
            lo = min(lo, float(values.min()))
            hi = max(hi, float(values.max()))
        ax.set(xlim=(-90, 90), xticks=np.arange(-90, 91, 30), ylim=(lo, hi), xlabel='Latitude', ylabel=ylabel, title=panel)
        ax.grid(True, linestyle=':', linewidth=.8, color='0.7')
        ax.legend(loc='upper left' if metric == 'SD' else 'lower left', fontsize=10, framealpha=.9)
    fig.tight_layout()
    path = out / 'val2_all_surf_cyc_inca.png'
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print('D7 combined plot:', path, '| common sites:', len(best), '| common station-months:', len(paired))
    return result


# ========================================================
# --- Main controller
VALIDATION = (('v1_check_3sites', Check3Sites), ('v2_check_all_surf', CheckAllSurf), ('v3_check_hippo', CheckHippo), ('v4_check_GR', CheckGR))


def run_stage(case='INCA', dry_run=False, steps=None):
    case = str(case).upper()
    if case not in ('CYC', 'INCA'):
        raise ValueError('D7 invalid case: ' + case)
    selected = tuple(steps) if steps is not None else tuple(x[0][:2] for x in VALIDATION)
    if not selected or not set(selected) <= {'v1', 'v2', 'v3', 'v4', 'compare'}:
        raise ValueError('D7 steps must be v1,v2,v3,v4,compare')
    jobs = [(name, cls) for name, cls in VALIDATION if name[:2] in selected]
    print('D7 VALIDATION:', case, '| version: outliers-20261130')
    print('Sequence:', ', '.join(s[0] for s in jobs))
    if dry_run:
        print('DRY-RUN: no validation files written')
        return
    os.environ['GCP_CASE'] = case
    if not jobs:
        from _set_case import SetCase
        plot_val2_cyc_inca(SetCase().project_root, required=True)
        return
    reader = ModelReader(case)
    print('D7 period:', reader.years)
    print('D7 D6 NC:', reader.nc)
    print('D7 model directories:', reader.dirs)
    print('D7 shared hourly Z:', reader.shared_z)
    print('D7 output:', reader.output)
    for name, cls in jobs:
        print('\n===', name, '===')
        cls(reader=reader)
        if name.startswith('v2'):
            plot_val2_cyc_inca(reader.root, required='compare' in selected)
    if 'compare' in selected and 'v2' not in selected:
        plot_val2_cyc_inca(reader.root, required=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--case', choices=['CYC', 'INCA'], default='INCA')
    parser.add_argument('--steps', default='v1,v2,v3,v4')
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    run_stage(args.case, args.dry_run, args.steps.split(','))
