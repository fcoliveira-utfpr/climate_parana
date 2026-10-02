"""
Consistency of the TerraClimate water deficit in the municipalities with
deficit-driven dominance (Andirá, Itambaracá and Jardim Olinda; Fig. 7).

Checks:
1. Classification margin: difference between the deficit index (H_def) and the
   thermal index (T_dom) and the municipalities with DEF >= 300 mm (dry belt).
2. Independent products: rank of the municipalities in mean annual
   precipitation (1991–2020) in TerraClimate, CHIRPS and ERA5-Land.
3. Persistence: annual DEF series (1991–2020) and rank in each year.
4. Seasonality: monthly climatology of PR, PET and DEF.
5. Station-based water balance: climatological Thornthwaite–Mather water
   balance with observed PR and FAO-56 ETo at the nearest INMET automatic
   stations, compared with the same balance computed with TerraClimate inputs
   for the same months (soil water capacity = maximum TerraClimate soil
   moisture at the station pixel, 1991–2020).

Outputs (folder validation_inmet/):
    deficit_margin.csv, deficit_products.csv, deficit_annual.csv,
    deficit_monthly.csv, deficit_station_wb.csv, FigureS7.png

Usage:
    python deficit_consistency.py [--refresh]
or, from the notebook:
    import deficit_consistency as dc
    res = dc.run()
"""

import io
import os
import sys
import unicodedata

import numpy as np
import pandas as pd

GEE_PROJECT = 'fcoliveira'
ASSET = 'projects/fcoliveira/assets/inmet_pr_mensal'
BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'validation_inmet')
DATA = os.path.join(BASE, 'dados_concatenados_zc.csv')
STATIONS = os.path.join(BASE, 'inmet', 'inmet_pr_estacoes.csv')

TARGET = ['ANDIRA', 'ITAMBARACA', 'JARDIM OLINDA']
WB_STATIONS = ['A850', 'A849', 'A842', 'A821']   # Paranapoema, Diamante do Norte, Nova Fátima, Joaquim Távora
LABEL = {'ANDIRA': 'Andirá', 'ITAMBARACA': 'Itambaracá', 'JARDIM OLINDA': 'Jardim Olinda',
         'A850': 'Paranapoema', 'A849': 'Diamante do Norte', 'A842': 'Nova Fátima', 'A821': 'Joaquim Távora'}


def key(s):
    s = ''.join(c for c in unicodedata.normalize('NFD', str(s)) if unicodedata.category(c) != 'Mn')
    return s.upper().replace("'", '').replace('-', ' ').strip()


def ee_init():
    import ee
    try:
        ee.Initialize(project=GEE_PROJECT)
    except Exception:
        ee.Authenticate()
        ee.Initialize(project=GEE_PROJECT)
    return ee


def download(fc, selectors):
    import requests
    url = fc.getDownloadURL(filetype='csv', selectors=selectors)
    return pd.read_csv(io.BytesIO(requests.get(url, timeout=900).content))


def cached(name, func, refresh):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, name)
    if refresh or not os.path.exists(path):
        func().to_csv(path, index=False)
    return pd.read_csv(path)


# =========================================================
# GEE EXTRACTIONS
# =========================================================
def _municipalities(ee):
    return (ee.FeatureCollection('projects/fcoliveira/assets/gadm41_BRA_2')
            .filter(ee.Filter.eq('NAME_1', 'Paraná')).select(['NAME_2']))


def get_monthly_tc():
    """TerraClimate monthly PR, PET, DEF and RO per municipality, 1991–2020."""
    ee = ee_init()
    mun = _municipalities(ee)
    tc = (ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE')
          .filterDate('1991-01-01', '2021-01-01').select(['pr', 'pet', 'def', 'ro']))

    def per(img):
        d = ee.Date(img.get('system:time_start'))
        im = img.multiply(ee.Image.constant([1, 0.1, 0.1, 1]))
        fc = im.reduceRegions(collection=mun, reducer=ee.Reducer.mean(), scale=4638.3, tileScale=4)
        return fc.map(lambda f: f.set({'ano': d.get('year'), 'mes': d.get('month')}))

    return download(tc.map(per).flatten(), ['NAME_2', 'ano', 'mes', 'pr', 'pet', 'def', 'ro'])


def get_products():
    """Mean annual precipitation 1991–2020 per municipality: TerraClimate, CHIRPS, ERA5-Land."""
    ee = ee_init()
    mun = _municipalities(ee)
    y0, y1 = '1991-01-01', '2021-01-01'
    tc = (ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE').filterDate(y0, y1)
          .select('pr').sum().divide(30).rename('tc_pr'))
    ch = (ee.ImageCollection('UCSB-CHG/CHIRPS/PENTAD').filterDate(y0, y1)
          .select('precipitation').sum().divide(30).rename('chirps_pr'))
    e5 = (ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR').filterDate(y0, y1)
          .select('total_precipitation_sum').sum().divide(30).multiply(1000).rename('era5_pr'))
    out = None
    for img, sc in [(tc, 4638.3), (ch, 5566), (e5, 11132)]:
        df = download(img.reduceRegions(collection=mun, reducer=ee.Reducer.mean(),
                                        scale=sc, tileScale=4).map(
            lambda f: f.set(img.bandNames().get(0), f.get('mean'))),
            ['NAME_2', img.bandNames().get(0).getInfo()])
        out = df if out is None else out.merge(df, on='NAME_2')
    return out


def get_station_pairs():
    """Valid station-months of the northern stations paired with TerraClimate PR and PET."""
    ee = ee_init()
    obs = (ee.FeatureCollection(ASSET)
           .filter(ee.Filter.inList('codigo', WB_STATIONS)).filter(ee.Filter.eq('valido', 1)))
    tc = (ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE')
          .filterDate('2007-01-01', '2024-01-01').select(['pr', 'pet', 'def']))

    def per(img):
        d = ee.Date(img.get('system:time_start')).format('YYYY-MM-dd')
        im = img.multiply(ee.Image.constant([1, 0.1, 0.1])).rename(['tc_pr', 'tc_pet', 'tc_def'])
        return im.reduceRegions(collection=obs.filter(ee.Filter.eq('data', d)),
                                reducer=ee.Reducer.first(), scale=4638.3)

    cols = ['codigo', 'estacao', 'ano', 'mes', 'valido_pr', 'valido_eto',
            'pr', 'eto', 'tc_pr', 'tc_pet', 'tc_def']
    pairs = download(tc.map(per).flatten(), cols)

    est = pd.read_csv(STATIONS)
    est = est[est['codigo'].isin(WB_STATIONS)]
    pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r.longitude, r.latitude]),
                                           {'codigo': r.codigo}) for r in est.itertuples()])
    soil = (ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE').filterDate('1991-01-01', '2021-01-01')
            .select('soil').max().multiply(0.1).rename('awc'))
    awc = download(soil.reduceRegions(collection=pts, reducer=ee.Reducer.first(), scale=4638.3)
                   .map(lambda f: f.set('awc', f.get('first'))), ['codigo', 'awc'])
    return pairs.merge(awc, on='codigo')


# =========================================================
# ANALYSES
# =========================================================
def classify(df):
    """Same classification as notebook 03."""
    df = df.copy()
    for v in ['def', 'ro', 'pet', 'tmmx']:
        df[v + '_n'] = (df[v] - df[v].min()) / (df[v].max() - df[v].min())
    df['H_def'] = df['def_n']
    df['H_sur'] = df['ro_n']
    df['T_dom'] = 0.5 * df['pet_n'] + 0.5 * df['tmmx_n']
    df['dom'] = (df[['H_def', 'H_sur', 'T_dom']].idxmax(axis=1)
                 .map({'H_def': 'Water Deficit', 'H_sur': 'Water Surplus', 'T_dom': 'Thermal Dominance'}))
    df['margin_def_minus_tdom'] = df['H_def'] - df['T_dom']
    return df


def municipal_data():
    df = pd.read_csv(DATA)
    df['variavel'] = df['variavel'].str.lower()
    return (df.pivot_table(index=['municipio', 'lat', 'lon', 'ZC'], columns='variavel',
                           values='valor', aggfunc='mean').reset_index())


def thornthwaite_mather(P, E, awc, cycles=20):
    """Climatological monthly water balance (Thornthwaite and Mather, 1955); returns monthly DEF."""
    S = awc
    for _ in range(cycles):
        dfc = []
        for p, e in zip(P, E):
            if p >= e:
                aet = e
                S = min(awc, S + p - e)
            else:
                Sn = S * np.exp(-(e - p) / awc)
                aet = p + (S - Sn)
                S = Sn
            dfc.append(e - aet)
    return np.array(dfc)


def station_wb(pairs):
    d = pairs[(pairs['valido_pr'] == 1) & (pairs['valido_eto'] == 1)]
    rows, monthly = [], []
    for (cod, est), g in d.groupby(['codigo', 'estacao']):
        C = g.groupby('mes')[['pr', 'eto', 'tc_pr', 'tc_pet', 'tc_def']].mean()
        awc = g['awc'].iloc[0]
        def_obs = thornthwaite_mather(C['pr'], C['eto'], awc)
        def_tc = thornthwaite_mather(C['tc_pr'], C['tc_pet'], awc)
        rows.append({
            'codigo': cod, 'estacao': est, 'n_months': len(g), 'awc_mm': awc,
            'PR_obs': C['pr'].sum(), 'PR_tc': C['tc_pr'].sum(),
            'ETo_obs': C['eto'].sum(), 'PET_tc': C['tc_pet'].sum(),
            'DEF_TM_obs': def_obs.sum(), 'DEF_TM_tc': def_tc.sum(),
            'DEF_TM_obsPR_tcPET': thornthwaite_mather(C['pr'], C['tc_pet'], awc).sum(),
            'DEF_TM_tcPR_obsETo': thornthwaite_mather(C['tc_pr'], C['eto'], awc).sum(),
            'DEF_tc_native': C['tc_def'].sum(),
        })
        monthly.append(pd.DataFrame({'codigo': cod, 'estacao': est, 'mes': C.index,
                                     'DEF_TM_obs': def_obs, 'DEF_TM_tc': def_tc,
                                     'DEF_tc_native': C['tc_def'].values}))
    return pd.DataFrame(rows), pd.concat(monthly, ignore_index=True)


# =========================================================
# FIGURE S7
# =========================================================
def figure_s7(res, path):
    import matplotlib.pyplot as plt
    from geobr import read_municipality, read_state

    m = res['margin']
    mun = read_municipality(code_muni='PR', year=2020).to_crs(epsg=4326)
    mun['key'] = mun['name_muni'].map(key)
    g = mun.merge(m[['key', 'def', 'dom']], on='key', how='left')
    pr = read_state(code_state='PR', year=2020).to_crs(epsg=4326)

    fig = plt.figure(figsize=(16, 11))
    ax = fig.add_subplot(2, 2, 1)
    g.plot(column='def', cmap='YlOrRd', ax=ax, edgecolor='grey', linewidth=0.1, legend=True,
           legend_kwds={'label': 'Annual DEF (mm)', 'shrink': 0.7})
    g[g['def'] >= 300].boundary.plot(ax=ax, edgecolor='black', linewidth=0.8)
    g[g['dom'] == 'Water Deficit'].plot(ax=ax, facecolor='none', edgecolor='blue',
                                        linewidth=1.8, hatch='///')
    pr.boundary.plot(ax=ax, edgecolor='black', linewidth=0.8)
    est = pd.read_csv(STATIONS)
    est = est[est['codigo'].isin(WB_STATIONS)]
    ax.scatter(est['longitude'], est['latitude'], marker='^', s=70, color='white',
               edgecolor='black', zorder=5, label='INMET stations in (d)')
    for r in est.itertuples():
        off = {'A849': (-40, 8), 'A850': (-10, 8)}.get(r.codigo, (4, -10))
        ax.annotate(LABEL[r.codigo], (r.longitude, r.latitude), xytext=off,
                    textcoords='offset points', fontsize=7)
    ax.legend(loc='lower left', fontsize=8)
    ax.set_xlim(-54.7, -49.5)
    ax.set_ylim(-24.2, -22.4)
    ax.set_title('(a) Annual DEF 1991–2020; black: DEF ≥ 300 mm; blue: deficit dominance',
                 fontsize=10, fontweight='bold')
    ax.set_xlabel('Longitude')
    ax.set_ylabel('Latitude')

    ax = fig.add_subplot(2, 2, 2)
    a = res['annual']
    for t, st in zip(TARGET, ['o-', 's-', '^-']):
        x = a[a['key'] == t]
        ax.plot(x['ano'], x['def'], st, markersize=4, label=LABEL[t])
    s = a.groupby('ano')['def']
    ax.plot(s.mean().index, s.mean(), 'k--', label='State mean')
    ax.fill_between(s.mean().index, s.quantile(0.1), s.quantile(0.9), color='grey', alpha=0.25,
                    label='State 10th–90th percentiles')
    ax.set_xlabel('Year')
    ax.set_ylabel('Annual DEF (mm)')
    ax.set_title('(b) Annual DEF, TerraClimate', fontsize=10, fontweight='bold')
    ax.legend(fontsize=8)

    ax = fig.add_subplot(2, 2, 3)
    mo = res['monthly']
    for t, st in zip(TARGET, ['o-', 's-', '^-']):
        x = mo[mo['key'] == t]
        ax.plot(x['mes'], x['def'], st, label=f'DEF {LABEL[t]}')
    x = mo[mo['key'] == 'STATE']
    ax.plot(x['mes'], x['def'], 'k--', label='DEF state mean')
    ax2 = ax.twinx()
    x = mo[mo['key'] == 'JARDIM OLINDA']
    ax2.bar(x['mes'], x['pr'], color='steelblue', alpha=0.25, label='PR Jardim Olinda')
    ax2.set_ylabel('PR (mm month$^{-1}$)')
    ax.set_zorder(ax2.get_zorder() + 1)
    ax.patch.set_visible(False)
    ax.set_xticks(range(1, 13))
    ax.set_xlabel('Month')
    ax.set_ylabel('DEF (mm month$^{-1}$)')
    ax.set_title('(c) Monthly climatology, TerraClimate 1991–2020', fontsize=10, fontweight='bold')
    ax.legend(fontsize=8, loc='upper left')

    ax = fig.add_subplot(2, 2, 4)
    w = res['station_wb']
    xi = np.arange(len(w))
    ax.bar(xi - 0.2, w['DEF_TM_obs'], 0.4, label='Observed PR and ETo', color='#d73027')
    ax.bar(xi + 0.2, w['DEF_TM_tc'], 0.4, label='TerraClimate PR and PET', color='grey')
    ax.set_xticks(xi)
    ax.set_xticklabels(w['codigo'].map(LABEL), fontsize=9)
    ax.set_ylabel('Annual DEF (mm)')
    ax.set_title('(d) Thornthwaite–Mather balance at INMET stations (same months)',
                 fontsize=10, fontweight='bold')
    ax.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(path, dpi=600, bbox_inches='tight')
    return fig


# =========================================================
# RUN
# =========================================================
def run(refresh=False, figures=True):
    m = classify(municipal_data())
    m['key'] = m['municipio'].map(key)
    margin = m.sort_values('def', ascending=False)[
        ['municipio', 'key', 'ZC', 'pr', 'pet', 'def', 'tmmx', 'H_def', 'T_dom', 'H_sur',
         'margin_def_minus_tdom', 'dom']]

    prod = cached('deficit_products_raw.csv', get_products, refresh)
    prod['key'] = prod['NAME_2'].map(key)
    for v in ['tc_pr', 'chirps_pr', 'era5_pr']:
        prod[v + '_rank'] = prod[v].rank().astype(int)

    mon = cached('deficit_tc_monthly_raw.csv', get_monthly_tc, refresh)
    mon['key'] = mon['NAME_2'].map(key)
    annual = mon.groupby(['key', 'ano'])[['pr', 'pet', 'def', 'ro']].sum().reset_index()
    annual['def_rank'] = annual.groupby('ano')['def'].rank(ascending=False).astype(int)
    median = annual.groupby('ano')['def'].median()
    annual['above_state_median'] = annual['def'].values > median.loc[annual['ano']].values
    monthly = mon.groupby(['key', 'mes'])[['pr', 'pet', 'def']].mean().reset_index()
    state = mon.groupby('mes')[['pr', 'pet', 'def']].mean().reset_index().assign(key='STATE')
    monthly = pd.concat([monthly[monthly['key'].isin(TARGET)], state], ignore_index=True)

    pairs = cached('deficit_station_pairs_raw.csv', get_station_pairs, refresh)
    wb, wb_month = station_wb(pairs)

    persist = (annual[annual['key'].isin(TARGET)].groupby('key')
               .agg(def_mean=('def', 'mean'), def_sd=('def', 'std'), def_min=('def', 'min'),
                    def_max=('def', 'max'), years_above_state_median=('above_state_median', 'sum'),
                    years_in_top40=('def_rank', lambda r: int((r <= 40).sum())))
               .reset_index())

    margin.round(3).to_csv(os.path.join(OUT, 'deficit_margin.csv'), index=False)
    prod.round(1).to_csv(os.path.join(OUT, 'deficit_products.csv'), index=False)
    annual[annual['key'].isin(TARGET)].round(1).to_csv(os.path.join(OUT, 'deficit_annual.csv'), index=False)
    monthly.round(1).to_csv(os.path.join(OUT, 'deficit_monthly.csv'), index=False)
    wb.round(1).to_csv(os.path.join(OUT, 'deficit_station_wb.csv'), index=False)

    res = {'margin': margin, 'products': prod, 'annual': annual, 'monthly': monthly,
           'persistence': persist, 'station_wb': wb, 'station_wb_monthly': wb_month}
    if figures:
        res['fig_s7'] = figure_s7(res, os.path.join(OUT, 'FigureS7.png'))
    return res


if __name__ == '__main__':
    res = run(refresh='--refresh' in sys.argv)
    pd.set_option('display.width', 250)
    print(res['margin'].head(25).round(3).to_string(index=False), '\n')
    p = res['products']
    print(p[p['key'].isin(TARGET)].round(1).to_string(index=False), '\n')
    print(res['persistence'].round(1).to_string(index=False), '\n')
    print(res['station_wb'].round(0).to_string(index=False))
