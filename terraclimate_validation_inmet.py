"""
Validation of TerraClimate against the INMET automatic weather stations of Paraná.

Monthly observations (2007–2023) from the 26 INMET automatic stations of Paraná
(GEE table asset built by INMET/inmet_para_gee_asset.py) are paired with the
TerraClimate image of the same month at the pixel containing each station.

Variables compared (station  x  TerraClimate):
    PR    monthly precipitation (mm)        x  pr
    Tmax  mean maximum air temperature (°C) x  tmmx
    Tmin  mean minimum air temperature (°C) x  tmmn
    ETo   FAO-56 Penman–Monteith (mm)       x  pet (ASCE Penman–Monteith, grass)

Only valid months are used (asset columns valido_pr, valido_temp, valido_eto).

Scales of evaluation:
    series       paired monthly values
    climatology  mean of the paired months for each station and calendar month
    annual       annual mean of each station (sum of the 12 monthly means for PR and ETo)

Outputs (folder validation_inmet/):
    pairs_monthly.csv          paired station-months (long format)
    metrics_pooled.csv         metrics for all stations together (all / without Maringá)
    metrics_station.csv        metrics for each station (paired monthly series)
    seasonal_bias.csv          mean bias for each calendar month
    altitude_correlation.csv   correlation between the annual error and altitude
    TableS2_stations.csv       stations and annual values (Supplementary Table S2)
    FigureS2.png               scatter plots and seasonal cycle of the bias
    FigureS3.png               spatial distribution of the annual bias

Usage:
    python terraclimate_validation_inmet.py            # uses the cached pairs if present
    python terraclimate_validation_inmet.py --refresh  # downloads the pairs again from GEE
or, from the notebook:
    import terraclimate_validation_inmet as tv
    res = tv.run()
"""

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ASSET = 'projects/fcoliveira/assets/inmet_pr_mensal'
GEE_PROJECT = 'fcoliveira'
TC_SCALE = 4638.3
PERIOD = ('2007-01-01', '2024-01-01')

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'validation_inmet')

# var: (observed column, TerraClimate column, validity flag, label, unit)
VARS = {
    'pr':   ('pr',   'tc_pr',   'valido_pr',   'PR',   'mm month$^{-1}$'),
    'tmax': ('tmax', 'tc_tmax', 'valido_temp', 'Tmax', '°C'),
    'tmin': ('tmin', 'tc_tmin', 'valido_temp', 'Tmin', '°C'),
    'eto':  ('eto',  'tc_pet',  'valido_eto',  'ETo',  'mm month$^{-1}$'),
}
SUM_VARS = ['pr', 'eto']          # accumulated variables (PBIAS is the main bias index)
OUTLIER = 'MARINGA'               # local anomaly of TerraClimate (see manuscript)


# =========================================================
# 1. PAIRING STATION-MONTHS WITH TERRACLIMATE (GEE)
# =========================================================
def download_pairs():
    """Extract TerraClimate at the station pixel for every valid station-month."""
    import ee
    import requests

    try:
        ee.Initialize(project=GEE_PROJECT)
    except Exception:
        ee.Authenticate()
        ee.Initialize(project=GEE_PROJECT)

    obs = ee.FeatureCollection(ASSET).filter(ee.Filter.eq('valido', 1))
    tc = (ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE')
          .filterDate(*PERIOD)
          .select(['pr', 'tmmx', 'tmmn', 'pet']))

    def per_image(img):
        date = ee.Date(img.get('system:time_start')).format('YYYY-MM-dd')
        img = (img.multiply(ee.Image.constant([1, 0.1, 0.1, 0.1]))      # scale factors
                  .rename(['tc_pr', 'tc_tmax', 'tc_tmin', 'tc_pet']))
        return img.reduceRegions(collection=obs.filter(ee.Filter.eq('data', date)),
                                 reducer=ee.Reducer.first(), scale=TC_SCALE)

    def add_coords(f):
        c = f.geometry().coordinates()
        return f.set({'lon': c.get(0), 'lat': c.get(1)})

    cols = ['codigo', 'estacao', 'lat', 'lon', 'altitude', 'data', 'ano', 'mes',
            'valido_pr', 'valido_temp', 'valido_eto', 'pr', 'eto', 'tmax', 'tmin',
            'tc_pr', 'tc_tmax', 'tc_tmin', 'tc_pet']
    res = tc.map(per_image).flatten().map(add_coords)
    url = res.getDownloadURL(filetype='csv', selectors=cols)
    df = pd.read_csv(pd.io.common.BytesIO(requests.get(url, timeout=600).content))

    # wide (one row per station-month) -> long (one row per station-month-variable)
    rows = []
    for v, (o, p, flag, *_) in VARS.items():
        x = df[df[flag] == 1]
        rows.append(pd.DataFrame({
            'codigo': x['codigo'], 'estacao': x['estacao'], 'lat': x['lat'], 'lon': x['lon'],
            'altitude': x['altitude'], 'ano': x['ano'], 'mes': x['mes'],
            'var': v, 'obs': x[o], 'tc': x[p],
        }))
    return pd.concat(rows, ignore_index=True)


def load_pairs(refresh=False):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, 'pairs_monthly.csv')
    if refresh or not os.path.exists(path):
        download_pairs().to_csv(path, index=False)
    return pd.read_csv(path)


# =========================================================
# 2. PERFORMANCE METRICS
# =========================================================
def metrics(o, p):
    """Bias, PBIAS, MAE, RMSE, r, NSE, Willmott's d, KGE and ratio of SDs."""
    o, p = np.asarray(o, float), np.asarray(p, float)
    e = p - o
    r = stats.pearsonr(o, p)[0]
    alpha = p.std() / o.std()
    beta = p.mean() / o.mean()
    return {
        'n': len(o),
        'obs_mean': o.mean(), 'tc_mean': p.mean(),
        'Bias': e.mean(),
        'PBIAS_%': 100 * e.sum() / o.sum(),
        'MAE': np.abs(e).mean(),
        'RMSE': np.sqrt((e ** 2).mean()),
        'r': r,
        'NSE': 1 - (e ** 2).sum() / ((o - o.mean()) ** 2).sum(),
        'd': 1 - (e ** 2).sum() / ((np.abs(p - o.mean()) + np.abs(o - o.mean())) ** 2).sum(),
        'KGE': 1 - np.sqrt((r - 1) ** 2 + (alpha - 1) ** 2 + (beta - 1) ** 2),
        'ratio_sd': alpha,
    }


def moriasi(nse, pbias):
    """Performance class for monthly data (Moriasi et al., 2007)."""
    pb = abs(pbias)
    if nse > 0.75 and pb < 10:
        return 'Very good'
    if nse > 0.65 and pb < 15:
        return 'Good'
    if nse > 0.50 and pb < 25:
        return 'Satisfactory'
    return 'Unsatisfactory'


def scales(L):
    """Paired monthly series, monthly climatology and annual means."""
    keys = ['var', 'codigo', 'estacao', 'lat', 'lon', 'altitude']
    clim = L.groupby(keys + ['mes'])[['obs', 'tc']].mean().reset_index()
    ann = clim.groupby(keys)[['obs', 'tc']].mean().reset_index()
    acc = ann['var'].isin(SUM_VARS)
    ann.loc[acc, ['obs', 'tc']] *= 12
    ann['error'] = ann['tc'] - ann['obs']
    ann['pbias'] = 100 * ann['error'] / ann['obs']
    return {'series': L, 'climatology': clim, 'annual': ann}


def evaluate(L):
    S = scales(L)

    pooled = []
    for scale, D in S.items():
        for subset, DD in [('all', D), (f'without {OUTLIER.title()}', D[D['estacao'] != OUTLIER])]:
            for v, g in DD.groupby('var'):
                m = metrics(g['obs'], g['tc'])
                pooled.append({'scale': scale, 'subset': subset, 'var': v, **m,
                               'class': moriasi(m['NSE'], m['PBIAS_%'])})
    pooled = pd.DataFrame(pooled)

    station = []
    for (v, cod, est, alt), g in L.groupby(['var', 'codigo', 'estacao', 'altitude']):
        m = metrics(g['obs'], g['tc'])
        station.append({'var': v, 'codigo': cod, 'estacao': est, 'altitude': alt, **m,
                        'class': moriasi(m['NSE'], m['PBIAS_%'])})
    station = pd.DataFrame(station)

    clim = S['climatology']
    seasonal = (clim.assign(error=clim['tc'] - clim['obs'])
                .groupby(['var', 'mes'])['error']
                .agg(['mean', lambda x: x.quantile(0.25), lambda x: x.quantile(0.75)])
                .set_axis(['bias', 'q25', 'q75'], axis=1)
                .reset_index())

    ann = S['annual']
    alt = []
    for v, g in ann.groupby('var'):
        y = g['pbias'] if v in SUM_VARS else g['error']
        r, p = stats.pearsonr(g['altitude'], y)
        alt.append({'var': v, 'error': 'PBIAS (%)' if v in SUM_VARS else 'Bias (°C)',
                    'r': r, 'p_value': p,
                    'n_within_10pct': int((g['pbias'].abs() <= 10).sum()), 'n': len(g)})
    alt = pd.DataFrame(alt)

    return {'pairs': L, 'scales': S, 'pooled': pooled, 'station': station,
            'seasonal': seasonal, 'altitude': alt}


# =========================================================
# 3. SUPPLEMENTARY TABLE S2
# =========================================================
def table_s2(res):
    ann = res['scales']['annual']
    period = (res['pairs'].groupby('codigo')['ano'].agg(['min', 'max'])
              .rename(columns={'min': 'first_year', 'max': 'last_year'}))
    nmon = res['pairs'].groupby(['codigo', 'var']).size().unstack().add_prefix('n_months_')
    wide = ann.pivot_table(index=['codigo', 'estacao', 'lat', 'lon', 'altitude'],
                           columns='var', values=['obs', 'tc'])
    wide.columns = [f'{v}_{s}' for s, v in wide.columns]
    t = wide.reset_index().merge(period, on='codigo').merge(nmon, on='codigo')
    t = t.rename(columns={'codigo': 'Code', 'estacao': 'Station', 'lat': 'Latitude',
                          'lon': 'Longitude', 'altitude': 'Altitude_m'})
    t['Station'] = t['Station'].str.title().str.replace('Mal. ', 'Marechal ', regex=False)
    return t.sort_values('Station').round(2)


# =========================================================
# 4. FIGURES
# =========================================================
def figure_s2(res, path):
    """Scatter plots of the paired months (top) and seasonal cycle of the bias (bottom)."""
    import matplotlib.pyplot as plt

    L, pooled, seas = res['pairs'], res['pooled'], res['seasonal']
    fig, axes = plt.subplots(2, 4, figsize=(19, 9.5))
    for col, (v, (_, _, _, short, unit)) in enumerate(VARS.items()):
        g = L[L['var'] == v]
        ax = axes[0, col]
        out = g['estacao'] == OUTLIER
        ax.scatter(g.loc[~out, 'obs'], g.loc[~out, 'tc'], s=6, color='grey', alpha=0.35,
                   label='Station-months')
        ax.scatter(g.loc[out, 'obs'], g.loc[out, 'tc'], s=6, color='#d73027', alpha=0.6,
                   label=OUTLIER.title())
        lo = min(g['obs'].min(), g['tc'].min())
        hi = max(g['obs'].max(), g['tc'].max())
        ax.plot([lo, hi], [lo, hi], 'k--', linewidth=1, label='1:1')
        a, b = np.polyfit(g['obs'], g['tc'], 1)
        ax.plot([lo, hi], [a * lo + b, a * hi + b], color='black', linewidth=1,
                label=f'Fit: {a:.2f}x{b:+.1f}')
        m = pooled[(pooled['scale'] == 'series') & (pooled['subset'] == 'all')
                   & (pooled['var'] == v)].iloc[0]
        u = unit.replace('$^{-1}$', '⁻¹')
        ax.text(0.04, 0.96,
                f"n = {int(m['n'])}\nr = {m['r']:.2f}\nBias = {m['Bias']:.1f} {u}\n"
                f"PBIAS = {m['PBIAS_%']:.1f}%\nRMSE = {m['RMSE']:.1f} {u}\n"
                f"NSE = {m['NSE']:.2f}\nd = {m['d']:.2f}\nKGE = {m['KGE']:.2f}",
                transform=ax.transAxes, va='top', fontsize=9,
                bbox=dict(facecolor='white', alpha=0.8))
        ax.set_xlabel(f'INMET ({unit})')
        ax.set_ylabel(f'TerraClimate ({unit})')
        ax.set_title(short if v != 'eto' else 'ETo (TerraClimate PET)', fontweight='bold')
        ax.legend(loc='lower right', fontsize=8)

        ax = axes[1, col]
        s = seas[seas['var'] == v]
        ax.fill_between(s['mes'], s['q25'], s['q75'], color='grey', alpha=0.3,
                        label='Interquartile range')
        ax.plot(s['mes'], s['bias'], 'o-', color='black', label='Mean bias')
        ax.axhline(0, color='black', linewidth=0.8)
        ax.set_xticks(range(1, 13))
        ax.set_xlabel('Month')
        ax.set_ylabel(f'Bias, TerraClimate − INMET ({unit})')
        ax.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(path, dpi=600, bbox_inches='tight')
    return fig


def figure_s3(res, path):
    """Annual bias of each station over the municipal CZ map of Paraná."""
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    import matplotlib.pyplot as plt
    from geobr import read_state

    ann = res['scales']['annual']
    pr = read_state(code_state='PR', year=2020).to_crs(epsg=4326)
    panels = [('pr', 'PR — PBIAS (%)', 'BrBG', 30, True),
              ('tmax', 'Tmax — Bias (°C)', 'RdBu_r', 3, False),
              ('tmin', 'Tmin — Bias (°C)', 'RdBu_r', 3, False),
              ('eto', 'ETo — PBIAS (%)', 'PuOr', 30, True)]

    fig, axes = plt.subplots(2, 2, figsize=(13, 10), subplot_kw={'projection': ccrs.PlateCarree()})
    minx, miny, maxx, maxy = pr.total_bounds
    for ax, (v, title, cmap, vlim, pct) in zip(axes.flat, panels):
        a = ann[ann['var'] == v]
        val = a['pbias'] if pct else a['error']
        ax.set_extent([minx - 0.3, maxx + 0.3, miny - 0.3, maxy + 0.3], crs=ccrs.PlateCarree())
        ax.add_feature(cfeature.LAND, facecolor='#F2F2F2')
        ax.add_feature(cfeature.BORDERS, linewidth=0.5)
        ax.add_feature(cfeature.COASTLINE, linewidth=0.5)
        pr.boundary.plot(ax=ax, edgecolor='black', linewidth=1.0, transform=ccrs.PlateCarree())
        sc = ax.scatter(a['lon'], a['lat'], c=val, cmap=cmap, vmin=-vlim, vmax=vlim, s=90,
                        edgecolor='black', linewidth=0.6, transform=ccrs.PlateCarree(), zorder=5)
        plt.colorbar(sc, ax=ax, orientation='horizontal', pad=0.07, shrink=0.75)
        gl = ax.gridlines(draw_labels=True, linewidth=0.5, color='gray', alpha=0.5, linestyle='--')
        gl.top_labels = False
        gl.right_labels = False
        ax.set_title(title, fontweight='bold')

    plt.tight_layout()
    plt.savefig(path, dpi=600, bbox_inches='tight')
    return fig


# =========================================================
# 5. RUN
# =========================================================
def run(refresh=False, figures=True):
    L = load_pairs(refresh)
    res = evaluate(L)

    res['pooled'].round(3).to_csv(os.path.join(OUT, 'metrics_pooled.csv'), index=False)
    res['station'].round(3).to_csv(os.path.join(OUT, 'metrics_station.csv'), index=False)
    res['seasonal'].round(3).to_csv(os.path.join(OUT, 'seasonal_bias.csv'), index=False)
    res['altitude'].round(3).to_csv(os.path.join(OUT, 'altitude_correlation.csv'), index=False)
    res['table_s2'] = table_s2(res)
    res['table_s2'].to_csv(os.path.join(OUT, 'TableS2_stations.csv'), index=False)

    if figures:
        res['fig_s2'] = figure_s2(res, os.path.join(OUT, 'FigureS2.png'))
        res['fig_s3'] = figure_s3(res, os.path.join(OUT, 'FigureS3.png'))
    return res


if __name__ == '__main__':
    res = run(refresh='--refresh' in sys.argv)
    pd.set_option('display.width', 250)
    cols = ['scale', 'subset', 'var', 'n', 'obs_mean', 'tc_mean', 'Bias', 'PBIAS_%',
            'MAE', 'RMSE', 'r', 'NSE', 'd', 'KGE', 'class']
    print(res['pooled'][cols].round(2).to_string(index=False))
    print()
    print(res['altitude'].round(3).to_string(index=False))
    print(f'\nOutputs saved in {OUT}')
