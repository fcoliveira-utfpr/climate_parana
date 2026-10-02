"""
Local anomaly of TerraClimate around Maringá (Paraná) and sensitivity of the results.

The validation against INMET stations (terraclimate_validation_inmet.py) showed
that TerraClimate is much colder and drier than the observations at Maringá,
where two independent stations (conventional 83767 and automatic A835) agree
with each other. This script:

1. Maps the anomaly: the 1991–2020 TerraClimate fields are compared with a
   regional background fitted outside a 60 km radius of Maringá
   (quadratic function of elevation, latitude and longitude). The residual
   inside the radius is the local anomaly. The same is done for WorldClim v1
   (baseline of the TerraClimate generation) and ERA5-Land (independent of
   the station interpolation used by WorldClim).
2. Tests the sensitivity of the climate dominance classification and of the
   CZ statistics to the anomaly:
     (a) excluding the municipalities within 30 km of Maringá;
     (b) removing the local anomaly from the TerraClimate fields
         (municipal mean of the residual subtracted from the municipal values).

Outputs (folder validation_inmet/):
    maringa_grid.csv              gridded fields and residuals (~4 km)
    maringa_radial_profile.csv    mean residual by distance from Maringá
    maringa_municipal_residual.csv residual and corrected values per municipality
    maringa_sensitivity.csv       dominance classes and CZ means in each scenario
    FigureS6.png                  maps of the anomaly and radial profile

Usage:
    python maringa_anomaly.py [--refresh]
or, from the notebook:
    import maringa_anomaly as ma
    res = ma.run()
"""

import os
import sys
import unicodedata

import numpy as np
import pandas as pd

GEE_PROJECT = 'fcoliveira'
BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'validation_inmet')
DATA = os.path.join(BASE, 'dados_concatenados_zc.csv')

MGA = (-51.933, -23.405)          # INMET automatic station A835 (lon, lat)
RADIUS = 60                       # km, radius of the local anomaly
EXCL = 30                         # km, municipalities excluded in scenario (a)
BOX = [-53.6, -24.9, -50.2, -21.9]
VARS = ['tmmn', 'tmmx', 'pr', 'pet', 'def', 'ro']
BINS = [0, 10, 20, 30, 40, 60, 80, 120, 250]


def dist_km(lon, lat):
    return np.hypot((lon - MGA[0]) * 102.0, (lat - MGA[1]) * 111.0)


def key(s):
    s = ''.join(c for c in unicodedata.normalize('NFD', str(s)) if unicodedata.category(c) != 'Mn')
    return s.upper().replace("'", '').replace('-', ' ').strip()


# =========================================================
# 1. GRIDDED FIELDS (GEE)
# =========================================================
def download_grid():
    import ee
    import requests

    try:
        ee.Initialize(project=GEE_PROJECT)
    except Exception:
        ee.Authenticate()
        ee.Initialize(project=GEE_PROJECT)

    tc = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE').filterDate('1991-01-01', '2021-01-01')
    P = tc.first().projection()
    tcm = (tc.select(VARS).mean()
           .multiply(ee.Image.constant([0.1, 0.1, 12, 1.2, 1.2, 12]))     # annual values
           .rename(VARS).reproject(P))
    wc1 = (ee.ImageCollection('WORLDCLIM/V1/MONTHLY').select(['tmin', 'tmax', 'prec']).mean()
           .multiply(ee.Image.constant([0.1, 0.1, 12]))
           .rename(['wc1_tmmn', 'wc1_tmmx', 'wc1_pr']).reproject(P))
    era5 = (ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR').filterDate('1991-01-01', '2021-01-01')
            .select(['temperature_2m_min', 'temperature_2m_max']).mean().subtract(273.15)
            .rename(['era5_tmmn', 'era5_tmmx']).reproject(P))
    dem = (ee.Image('USGS/SRTMGL1_003')
           .reduceResolution(ee.Reducer.mean(), maxPixels=65536, bestEffort=True)
           .reproject(P).rename('elev'))

    gadm = (ee.FeatureCollection('projects/fcoliveira/assets/gadm41_BRA_2')
            .filter(ee.Filter.eq('NAME_1', 'Paraná')))
    gadm = gadm.map(lambda f: f.set('mid', ee.Number.parse(
        ee.String(f.get('GID_2')).replace(r'BRA\.\d+\.', '').replace('_.*', ''))))
    mid = gadm.reduceToImage(['mid'], ee.Reducer.first()).rename('mid').reproject(P)

    img = (tcm.addBands(wc1).addBands(era5).addBands(dem).addBands(mid)
           .addBands(ee.Image.pixelLonLat()))
    s = img.sample(region=ee.Geometry.Rectangle(BOX), scale=4638.3, geometries=False)
    url = s.getDownloadURL(filetype='csv')
    grid = pd.read_csv(pd.io.common.BytesIO(requests.get(url, timeout=600).content))
    grid = grid.drop(columns=['system:index', '.geo'], errors='ignore')

    names = pd.DataFrame([f['properties'] for f in
                          gadm.select(['mid', 'NAME_2']).getInfo()['features']])
    return grid.merge(names, on='mid', how='left')


def load_grid(refresh=False):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, 'maringa_grid.csv')
    if refresh or not os.path.exists(path):
        download_grid().to_csv(path, index=False)
    return pd.read_csv(path)


# =========================================================
# 2. LOCAL ANOMALY (residual from the regional background)
# =========================================================
def residuals(g):
    g = g.copy()
    g['dist'] = dist_km(g['longitude'], g['latitude'])
    far = g['dist'] > RADIUS
    X = np.c_[np.ones(len(g)), g['elev'], g['latitude'], g['longitude'],
              g['latitude'] ** 2, g['longitude'] ** 2, g['latitude'] * g['longitude']]
    fit = []
    cols = VARS + ['wc1_tmmn', 'wc1_tmmx', 'wc1_pr', 'era5_tmmn', 'era5_tmmx']
    for v in cols:
        b = np.linalg.lstsq(X[far], g.loc[far, v], rcond=None)[0]
        bg = X @ b
        r2 = 1 - ((g.loc[far, v] - bg[far]) ** 2).sum() / ((g.loc[far, v] - g.loc[far, v].mean()) ** 2).sum()
        g[v + '_res'] = g[v] - bg
        fit.append({'var': v, 'R2_background': r2})
    return g, pd.DataFrame(fit)


def radial_profile(g):
    cols = [c for c in g.columns if c.endswith('_res')]
    return (g.assign(dist_bin=pd.cut(g['dist'], BINS))
            .groupby('dist_bin', observed=True)[cols].mean().reset_index())


# =========================================================
# 3. SENSITIVITY OF THE MUNICIPAL RESULTS
# =========================================================
def municipal_data():
    df = pd.read_csv(DATA)
    df['variavel'] = df['variavel'].str.lower()
    return (df.pivot_table(index=['municipio', 'lat', 'lon', 'ZC'], columns='variavel',
                           values='valor', aggfunc='mean').reset_index())


def classify(df):
    """Same classification as notebook 03 (min–max normalization over the state)."""
    df = df.copy()
    for v in ['def', 'ro', 'pet', 'tmmx']:
        df[v + '_n'] = (df[v] - df[v].min()) / (df[v].max() - df[v].min())
    df['termico'] = 0.5 * df['pet_n'] + 0.5 * df['tmmx_n']
    df['dom'] = (df[['def_n', 'ro_n', 'termico']].idxmax(axis=1)
                 .map({'def_n': 'Water Deficit', 'ro_n': 'Water Surplus', 'termico': 'Thermal Dominance'}))
    return df


def municipal_residual(g, m):
    """Mean residual inside each municipality (only within RADIUS; zero outside)."""
    res_cols = [v + '_res' for v in VARS]
    gi = g[g['dist'] <= RADIUS].copy()
    gi['key'] = gi['NAME_2'].map(key)
    r = gi.groupby('key')[res_cols].mean()
    m = m.copy()
    m['key'] = m['municipio'].map(key)
    m = m.join(r, on='key')
    # names not matched with GADM: mean residual of the pixels within 6 km of the centroid
    for i in m.index[m[res_cols[0]].isna()]:
        near = (np.hypot((g['longitude'] - m.at[i, 'lon']) * 102.0,
                         (g['latitude'] - m.at[i, 'lat']) * 111.0) <= 6) & (g['dist'] <= RADIUS)
        if near.any():
            for c in res_cols:
                m.at[i, c] = g.loc[near, c].mean()
    m[res_cols] = m[res_cols].fillna(0.0)
    m['dist'] = dist_km(m['lon'], m['lat'])
    for v in VARS:
        m[v + '_corr'] = m[v] - m[v + '_res']
    return m


def sensitivity(m):
    base = classify(m)
    excl = classify(m[m['dist'] > EXCL])
    corr = classify(m.assign(**{v: m[v + '_corr'] for v in VARS}))

    rows = []
    for name, df in [('original', base), (f'(a) excluding municipalities within {EXCL} km', excl),
                     ('(b) local anomaly removed', corr)]:
        changed = (df['dom'] != base.loc[df.index, 'dom']).sum()
        counts = df['dom'].value_counts()
        rows.append({'scenario': name, 'n_municipalities': len(df),
                     'Thermal Dominance': counts.get('Thermal Dominance', 0),
                     'Water Surplus': counts.get('Water Surplus', 0),
                     'Water Deficit': counts.get('Water Deficit', 0),
                     'class_changes': changed})
    classes = pd.DataFrame(rows)

    zones = sorted(m.loc[m['dist'] <= RADIUS, 'ZC'].unique())
    cz = []
    for z in zones:
        for name, df in [('original', m), ('(a) excluded', m[m['dist'] > EXCL]),
                         ('(b) corrected', m.assign(**{v: m[v + '_corr'] for v in VARS}))]:
            cz.append({'ZC': z, 'scenario': name, **df.loc[df['ZC'] == z, VARS].mean().to_dict()})
    return classes, pd.DataFrame(cz), base, corr


# =========================================================
# 4. FIGURE S6
# =========================================================
def figure_s6(g, prof, path):
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    fig = plt.figure(figsize=(17, 9.5))
    gs = GridSpec(2, 4, figure=fig)
    panels = [('tmmn', 'TerraClimate T$_{min}$ (°C)', 'coolwarm', None),
              ('tmmn_res', 'TerraClimate T$_{min}$ local anomaly (°C)', 'RdBu_r', 2.5),
              ('tmmx_res', 'TerraClimate T$_{max}$ local anomaly (°C)', 'RdBu_r', 2.5),
              ('pr_res', 'TerraClimate PR local anomaly (mm)', 'BrBG', 200),
              ('elev', 'Elevation (m)', 'terrain', None),
              ('wc1_tmmn_res', 'WorldClim v1 T$_{min}$ local anomaly (°C)', 'RdBu_r', 2.5),
              ('era5_tmmn_res', 'ERA5-Land T$_{min}$ local anomaly (°C)', 'RdBu_r', 2.5)]
    for k, (c, title, cmap, lim) in enumerate(panels):
        ax = fig.add_subplot(gs[k // 4, k % 4])
        kw = dict(vmin=-lim, vmax=lim) if lim else {}
        sc = ax.scatter(g['longitude'], g['latitude'], c=g[c], s=7, marker='s', cmap=cmap, **kw)
        ax.add_patch(plt.Circle(MGA, RADIUS / 106.0, fill=False, linestyle='--', linewidth=0.8))
        ax.plot(*MGA, marker='*', color='black', markersize=12, markerfacecolor='none')
        ax.set_aspect('equal')
        ax.set_title(f'({"abcdefg"[k]}) {title}', fontsize=10, fontweight='bold')
        ax.tick_params(labelsize=8)
        plt.colorbar(sc, ax=ax, shrink=0.75)

    ax = fig.add_subplot(gs[1, 3])
    mid = [(a + b) / 2 for a, b in zip(BINS[:-1], BINS[1:])][:len(prof)]
    for c, lbl, st in [('tmmn_res', 'TerraClimate T$_{min}$', 'o-'),
                       ('tmmx_res', 'TerraClimate T$_{max}$', 's-'),
                       ('wc1_tmmn_res', 'WorldClim v1 T$_{min}$', '^--'),
                       ('era5_tmmn_res', 'ERA5-Land T$_{min}$', 'v:')]:
        ax.plot(mid, prof[c], st, label=lbl)
    ax.axhline(0, color='black', linewidth=0.8)
    ax.axvline(RADIUS, color='grey', linestyle='--', linewidth=0.8)
    ax.set_xlabel('Distance from Maringá (km)')
    ax.set_ylabel('Mean local anomaly (°C)')
    ax.set_title('(h) Radial profile', fontsize=10, fontweight='bold')
    ax.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(path, dpi=600, bbox_inches='tight')
    return fig


# =========================================================
# 5. RUN
# =========================================================
def run(refresh=False, figures=True):
    g, fit = residuals(load_grid(refresh))
    prof = radial_profile(g)
    m = municipal_residual(g, municipal_data())
    classes, cz, base, corr = sensitivity(m)

    prof.round(3).to_csv(os.path.join(OUT, 'maringa_radial_profile.csv'), index=False)
    cols = ['municipio', 'ZC', 'dist'] + [c for v in VARS for c in (v, v + '_res', v + '_corr')]
    near = m[m['dist'] <= RADIUS][cols].sort_values('dist')
    near.round(2).to_csv(os.path.join(OUT, 'maringa_municipal_residual.csv'), index=False)
    pd.concat([classes.assign(table='classes'), cz.assign(table='CZ means')]).round(2).to_csv(
        os.path.join(OUT, 'maringa_sensitivity.csv'), index=False)

    res = {'grid': g, 'fit': fit, 'profile': prof, 'municipal': near,
           'classes': classes, 'cz': cz}
    if figures:
        res['fig_s6'] = figure_s6(g, prof, os.path.join(OUT, 'FigureS6.png'))
    return res


if __name__ == '__main__':
    res = run(refresh='--refresh' in sys.argv)
    pd.set_option('display.width', 250)
    print(res['fit'].round(3).to_string(index=False), '\n')
    print(res['profile'].round(2).to_string(index=False), '\n')
    print(res['classes'].to_string(index=False), '\n')
    print(res['cz'].round(2).to_string(index=False))
