"""
Converte os dados tratados das estações automáticas do INMET (Paraná) em
tabelas CSV prontas para upload manual como *table asset* no Google Earth Engine.

Entrada
-------
- <pasta_estacao>/Dados_tratados/<estacao>_<ano>_<pct>_faltantes.xlsx
  (dados diários: Tmax, Tmin, UR, U2, Rs, Chuva, Pres, Qualidade_dado;
  dias com falha preenchidos com o BR-DWGD, Xavier et al., 2022, e marcados
  com Qualidade_dado = 1)
- estacoes_inmet_pr.csv  (código, nome, latitude, longitude, altitude;
  obtido do catálogo do INMET: https://apitempo.inmet.gov.br/estacoes/T)

Os arquivos *_concat.xlsx NÃO são usados (estão incompletos em algumas
estações, ex.: Castro só tem 2007–2012 e 2021).

Saída (pasta gee_asset/)
------------------------
- inmet_pr_diario.csv  : uma linha por estação × dia
- inmet_pr_mensal.csv  : uma linha por estação × mês (agregação dos dias)
- inmet_pr_estacoes.csv: uma linha por estação (metadados + período)

Todas têm as colunas `latitude` e `longitude` (WGS84), que o GEE reconhece
automaticamente como geometria de ponto no upload de CSV
(Assets > NEW > CSV file). As datas vão como texto ISO (`data`) e como
`system:time_start` (ms desde 1970-01-01 UTC), para que `filterDate`
funcione direto na FeatureCollection.

ETo diária: FAO-56 Penman–Monteith (Allen et al., 1998), com Rs medida.

Critério de mês válido (coluna `valido` no mensal): mês completo no arquivo
e no máximo `MAX_DIAS_FLAG` dias com Qualidade_dado = 1. Como o tratamento não
marca falhas de sensor que gravam zeros, há também flags por variável:
`valido_pr` (exclui sequências de >= 2 meses com chuva total 0),
`valido_temp` (Tmax > Tmin), `valido_rs` (Rs média >= RS_MIN),
`valido_u2` (U2 média >= U2_MIN) e `valido_eto` (temp, Rs e U2 válidos).

Uso:  python inmet_para_gee_asset.py
"""

import glob
import os
import re
import unicodedata

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
SAIDA = os.path.join(BASE, 'gee_asset')
MAX_DIAS_FLAG = 3
RS_MIN = 5.0    # MJ m-2 d-1: média mensal abaixo disso = piranômetro com falha
U2_MIN = 0.3    # m s-1: média mensal abaixo disso = anemômetro travado

COLUNAS = {
    'Data': 'data',
    'Tmax (°C)': 'tmax',
    'Tmin (°C)': 'tmin',
    'UR (%)': 'ur',
    'U2 (m/s)': 'u2',
    'Rs (MJ/m²d)': 'rs',
    'Rs (MJ/m²d)_x': 'rs',
    'Chuva (mm)': 'pr',
    'Pres (kPa)': 'pres',
    'Qualidade_dado': 'flag',
}


def chave(s):
    """Nome sem acento, maiúsculo, sem '_' e com 'MAL.' por extenso."""
    s = ''.join(c for c in unicodedata.normalize('NFD', str(s))
                if unicodedata.category(c) != 'Mn')
    return s.upper().replace('_', ' ').replace('MAL. ', 'MARECHAL ').strip()


def eto_fao56(df, lat, z):
    """ETo diária (mm/d) pelo método FAO-56 Penman–Monteith."""
    tmean = (df['tmax'] + df['tmin']) / 2
    es_fun = lambda t: 0.6108 * np.exp(17.27 * t / (t + 237.3))
    es = (es_fun(df['tmax']) + es_fun(df['tmin'])) / 2
    ea = df['ur'] / 100 * es
    delta = 4098 * es_fun(tmean) / (tmean + 237.3) ** 2
    gamma = 0.665e-3 * df['pres']

    # radiação extraterrestre (Ra) e de céu claro (Rso)
    J = df['data'].dt.dayofyear
    phi = np.radians(lat)
    dr = 1 + 0.033 * np.cos(2 * np.pi * J / 365)
    dec = 0.409 * np.sin(2 * np.pi * J / 365 - 1.39)
    ws = np.arccos(-np.tan(phi) * np.tan(dec))
    ra = (24 * 60 / np.pi) * 0.0820 * dr * (
        ws * np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.sin(ws))
    rso = (0.75 + 2e-5 * z) * ra

    rns = (1 - 0.23) * df['rs']
    sigma = 4.903e-9
    rnl = (sigma * ((df['tmax'] + 273.16) ** 4 + (df['tmin'] + 273.16) ** 4) / 2
           * (0.34 - 0.14 * np.sqrt(ea.clip(lower=0)))
           * (1.35 * (df['rs'] / rso).clip(upper=1.0) - 0.35))
    rn = rns - rnl

    eto = ((0.408 * delta * rn + gamma * 900 / (tmean + 273) * df['u2'] * (es - ea))
           / (delta + gamma * (1 + 0.34 * df['u2'])))
    return eto.clip(lower=0)


def ler_estacao(pasta):
    """Concatena os arquivos anuais tratados de uma estação."""
    arquivos = sorted(glob.glob(os.path.join(BASE, pasta, 'Dados_tratados', '*_faltantes.xlsx')))
    partes = []
    for f in arquivos:
        x = pd.read_excel(f)
        x = x.drop(columns=[c for c in x.columns if str(c).startswith('Unnamed')])
        x = x.rename(columns=COLUNAS)
        x['pct_faltantes_arquivo'] = float(re.search(r'_([\d.]+)_faltantes', f).group(1))
        partes.append(x)
    df = pd.concat(partes, ignore_index=True)
    df['data'] = pd.to_datetime(df['data'])
    return df.drop_duplicates('data').sort_values('data').reset_index(drop=True)


def main():
    os.makedirs(SAIDA, exist_ok=True)
    meta = pd.read_csv(os.path.join(BASE, 'estacoes_inmet_pr.csv'), dtype={'codigo': str})
    meta['chave'] = meta['nome'].map(chave)

    pastas = [p for p in sorted(os.listdir(BASE))
              if os.path.isdir(os.path.join(BASE, p, 'Dados_tratados'))]

    diario = []
    for pasta in pastas:
        m = meta[meta['chave'] == chave(pasta)]
        if m.empty:
            print(f'[AVISO] sem metadados para a pasta {pasta!r}; ignorada')
            continue
        m = m.iloc[0]
        df = ler_estacao(pasta)
        df['eto'] = eto_fao56(df, m['latitude'], m['altitude'])
        df['codigo'] = m['codigo']
        df['estacao'] = m['nome']
        df['latitude'] = m['latitude']
        df['longitude'] = m['longitude']
        df['altitude'] = m['altitude']
        diario.append(df)
        print(f'{m["codigo"]} {m["nome"]:<22s} {df["data"].min().date()} a '
              f'{df["data"].max().date()}  {len(df):5d} dias  '
              f'{100 * df["flag"].mean():5.1f}% com flag')

    d = pd.concat(diario, ignore_index=True)
    d['ano'] = d['data'].dt.year
    d['mes'] = d['data'].dt.month

    # ---------------- mensal ----------------
    g = d.groupby(['codigo', 'ano', 'mes'])
    mensal = g.agg(
        estacao=('estacao', 'first'),
        latitude=('latitude', 'first'),
        longitude=('longitude', 'first'),
        altitude=('altitude', 'first'),
        n_dias=('data', 'size'),
        n_flag=('flag', 'sum'),
        pr=('pr', 'sum'),
        eto=('eto', 'sum'),
        tmax=('tmax', 'mean'),
        tmin=('tmin', 'mean'),
        ur=('ur', 'mean'),
        u2=('u2', 'mean'),
        rs=('rs', 'mean'),
        pres=('pres', 'mean'),
    ).reset_index()
    dias_mes = pd.to_datetime(dict(year=mensal['ano'], month=mensal['mes'], day=1)).dt.days_in_month
    mensal['valido'] = ((mensal['n_dias'] == dias_mes)
                        & (mensal['n_flag'] <= MAX_DIAS_FLAG)).astype(int)

    # Falhas de sensor que o tratamento não marcou (valores zerados por meses).
    # Chuva: mês com total 0 dentro de uma sequência de >= 2 meses com total 0.
    mensal = mensal.sort_values(['codigo', 'ano', 'mes']).reset_index(drop=True)
    zero = mensal['pr'] == 0
    bloco = (zero != zero.groupby(mensal['codigo']).shift()).cumsum()
    run_zero = zero.groupby([mensal['codigo'], bloco]).transform('size').where(zero, 0)
    mensal['valido_pr'] = (mensal['valido'].astype(bool) & (run_zero < 2)).astype(int)
    mensal['valido_temp'] = (mensal['valido'].astype(bool)
                             & (mensal['tmax'] > mensal['tmin'])).astype(int)
    mensal['valido_rs'] = (mensal['valido'].astype(bool) & (mensal['rs'] >= RS_MIN)).astype(int)
    mensal['valido_u2'] = (mensal['valido'].astype(bool) & (mensal['u2'] >= U2_MIN)).astype(int)
    mensal['valido_eto'] = (mensal['valido_temp'].astype(bool) & mensal['valido_rs'].astype(bool)
                            & mensal['valido_u2'].astype(bool)).astype(int)
    inicio_mes = pd.to_datetime(dict(year=mensal['ano'], month=mensal['mes'], day=1))
    mensal['data'] = inicio_mes.dt.strftime('%Y-%m-%d')
    mensal['system:time_start'] = (inicio_mes - pd.Timestamp('1970-01-01')) // pd.Timedelta('1ms')

    # ---------------- diário ----------------
    d['system:time_start'] = (d['data'] - pd.Timestamp('1970-01-01')) // pd.Timedelta('1ms')
    d['data'] = d['data'].dt.strftime('%Y-%m-%d')

    col_d = ['codigo', 'estacao', 'latitude', 'longitude', 'altitude', 'data', 'ano', 'mes',
             'system:time_start', 'pr', 'eto', 'tmax', 'tmin', 'ur', 'u2', 'rs', 'pres', 'flag',
             'pct_faltantes_arquivo']
    col_m = ['codigo', 'estacao', 'latitude', 'longitude', 'altitude', 'data', 'ano', 'mes',
             'system:time_start', 'n_dias', 'n_flag', 'valido', 'valido_pr', 'valido_temp',
             'valido_rs', 'valido_u2', 'valido_eto', 'pr', 'eto', 'tmax', 'tmin',
             'ur', 'u2', 'rs', 'pres']

    d[col_d].round(3).to_csv(os.path.join(SAIDA, 'inmet_pr_diario.csv'), index=False)
    mensal[col_m].round(3).to_csv(os.path.join(SAIDA, 'inmet_pr_mensal.csv'), index=False)

    # ---------------- estações ----------------
    est = mensal.groupby('codigo').agg(
        estacao=('estacao', 'first'),
        latitude=('latitude', 'first'),
        longitude=('longitude', 'first'),
        altitude=('altitude', 'first'),
        ano_inicio=('ano', 'min'),
        ano_fim=('ano', 'max'),
        n_meses=('valido', 'size'),
        n_meses_validos=('valido', 'sum'),
        n_validos_pr=('valido_pr', 'sum'),
        n_validos_temp=('valido_temp', 'sum'),
        n_validos_eto=('valido_eto', 'sum'),
    ).reset_index()
    est.to_csv(os.path.join(SAIDA, 'inmet_pr_estacoes.csv'), index=False)

    print(f'\nDiário : {len(d):6d} linhas')
    print(f'Mensal : {len(mensal):6d} linhas ({mensal["valido"].sum()} meses válidos)')
    print(f'Estações: {len(est)}')
    print(f'Arquivos salvos em {SAIDA}')


if __name__ == '__main__':
    main()
