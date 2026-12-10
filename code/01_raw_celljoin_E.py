"""CIRC: composition of circulatory deaths (heart disease I20-I51 / [heart disease + cerebrovascular disease I60-I69]).
Raw table: parquet extracted from KOSIS DT_1B34E13 (district x sex x cause; read only).
District join: only through the district code map (a district code table independent of cause). No joins on names.
Checks: national totals (both sexes, men, women) = national table DT_1B34E01 (903+904, 905), total = men + women, 92 = 93 + 94,
        sum of general districts = city row, '-' handling, zero and small cells, Sejong, Cheongju, Changwon, Jeju, Seogwipo, Bucheon, Gunwi.
Expected share: for heart and cerebrovascular deaths separately, sex x 18 age-band indirectly standardised expected deaths (national rate x district sex-age population),
        rescaled to the observed yearly total, then p0 = E_h / (E_h + E_c).
        Also built: age-only p0 and crude p0 (yearly national share). The observed outcome is not used to compute expected values."""
import os, re, hashlib, unicodedata as u, numpy as np, pandas as pd
# Labels exactly as they appear in the KOSIS source files and in the district code table. They must match those files, so they stay in Korean.
ALL, MALE, FEMALE = '계', '남자', '여자'   # sex labels: both sexes (total), male, female
DEATHS_ITEM = '사망자수'                  # item label: number of deaths
AGE_UNKNOWN = '연령미상'                  # age label: age unknown
AGE_0, AGE_1_4, AGE_85_89, AGE_90_PLUS, AGE_SUFFIX = '0세', '1-4세', '85-89세', '90세이상', '세'   # age labels: age 0, 1-4, 85-89, 90 and over, suffix "years"
ROLE_EXCLUDED, ROLE_CITY, ROLE_GU = '제외', '시군구', '일반구'   # role labels in the code table: excluded, city/county/district row, general district of a large city
O = os.environ['WORK_DIR']; H = os.environ['PANEL_ROOT']
N = lambda s: re.sub(r'\s', '', u.normalize('NFC', str(s))); sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
PQ = os.environ['DEATHS_PARQUET']; print('parquet SHA-256', sha(PQ))
assert sha(PQ).startswith('9f6c26f6d487')
D = pd.read_parquet(PQ); D = D[D.C1.isin(['9', '91', '92', '93', '94', '95'])].rename(columns={'C2': 'code', 'C3_NM': 'sex'})
print('causes', D.groupby(['C1', 'C1_NM']).size().to_dict())
D['year'] = D.PRD_DE.astype(int); D['dash'] = D.DT.eq('-'); D['v'] = pd.to_numeric(D.DT.replace('-', '0'), errors='raise')
X = pd.read_csv(f'{O}/code_tables/KOSIS_C2_229_map.csv', dtype=str)
un = sorted(set(D.code) - set(X.kosis_code) - {c for c in D.code if len(c) == 2}); print('non-province codes not linked', len(un), un[:20])
ex = X[X.role == ROLE_EXCLUDED].kosis_code.map(lambda c: D[D.code == c].v.sum()); print('sum of values of excluded codes (should be 0)', int(ex.sum()))
M = D.merge(X[X.role != ROLE_EXCLUDED][['kosis_code', 'sigungu_cd', 'role']], left_on='code', right_on='kosis_code', how='inner')
x = M.rename(columns={'sigungu_cd': 't'})[['t', 'year', 'sex', 'C1', 'role', 'v', 'dash', 'code']]
city = x[x.role == ROLE_CITY]; full = set(zip(city.t, city.year))
use = x[(x.role == ROLE_CITY) | ~pd.Series(list(zip(x.t, x.year)), index=x.index).isin(full)]
S = use.groupby(['t', 'year', 'C1', 'sex']).v.sum().unstack(['C1', 'sex'])
print('cells', len(S), '| areas', S.index.get_level_values(0).nunique())
assert len(S) == 3206
# Compare with the national table
L = pd.read_csv(os.environ['NATIONAL_CSV'], encoding='utf-8-sig', dtype={'cause_code': str})
L = L[(L['item'] == DEATHS_ITEM) & L.year.between(2011, 2024)]
def nat(codes, sex=ALL, age=ALL): return L[L.cause_code.isin(codes) & (L.sex == sex) & (L.age == age)].groupby('year').value.sum()
for c1, codes in (('92', ['903', '904']), ('95', ['905']), ('93', ['903']), ('9', ['9']), ('91', ['902'])):
    for sx in (ALL, MALE, FEMALE):
        d = (S[(c1, sx)].groupby('year').sum() - nat(codes, sx)).abs().max(); print(f'national comparison {c1} {sx}: max difference {d}'); assert d == 0
pq_nat = D[D.code == '00'].pivot_table(index='year', columns=['C1', 'sex'], values='v', aggfunc='sum')
print('parquet national row - district sum (92, 95 total), max difference', float((pq_nat[('92', ALL)] - S[('92', ALL)].groupby('year').sum()).abs().max()), float((pq_nat[('95', ALL)] - S[('95', ALL)].groupby('year').sum()).abs().max()))
for c1 in ('92', '95'):
    print(f'{c1} total = men + women violations', int(((S[(c1, ALL)] - S[(c1, MALE)] - S[(c1, FEMALE)]).abs() > 0).sum()))
print('92 = 93 + 94 violations (total)', int(((S[('92', ALL)] - S[('93', ALL)] - S[('94', ALL)]).abs() > 0).sum()))
dash = use[use.C1.isin(['92', '95'])].groupby(['t', 'year']).dash.sum(); print('"-" rows (92 and 95, all sexes)', int(dash.sum()))
gu = x[(x.role == ROLE_GU) & (x.C1 == '92') & (x.sex == ALL)].groupby(['t', 'year']).v.sum(); ci = city[(city.C1 == '92') & (city.sex == ALL)].groupby(['t', 'year']).v.sum().reindex(gu.index)
dd = (gu - ci).dropna(); print('sum of general districts - city row (heart, total): compared', len(dd), 'different', int((dd != 0).sum()), dd[dd != 0].head(12).to_dict())
Z = pd.DataFrame({'heart': S[('92', ALL)], 'cerebro': S[('95', ALL)], 'ihd': S[('93', ALL)], 'oth_heart': S[('94', ALL)], 'circ_all': S[('9', ALL)], 'hypert': S[('91', ALL)],
                  'heart_m': S[('92', MALE)], 'heart_f': S[('92', FEMALE)], 'cerebro_m': S[('95', MALE)], 'cerebro_f': S[('95', FEMALE)]}).astype(int)
Z['n'] = Z.heart + Z.cerebro
print('cells with n=0', int((Z.n == 0).sum()), '| cells with n<20', int((Z.n < 20).sum()), '| n<50', int((Z.n < 50).sum()), '| min n', int(Z.n.min()), '| median', float(Z.n.median()))
print('national heart share (by year)', (Z.heart.groupby('year').sum() / Z.n.groupby('year').sum()).round(4).to_dict())
# Expected share (sex x 18 age-band indirect standardisation)
POP = pd.read_csv(f'{H}/04_panel/sex_age_population_229x14_v1.csv', dtype={'t': str}); B18 = [c for c in POP.columns if c not in ('t', 'year', 'sex')]
assert POP[B18].notna().all().all() and len(POP) == 3206 * 2
def b18(a):
    a = N(a)
    if a in (AGE_0, AGE_1_4): return '0-4'
    if a in (AGE_85_89, AGE_90_PLUS): return '85+'
    m = re.fullmatch(r'(\d+)-(\d+)' + AGE_SUFFIX, a); return f'{m[1]}-{m[2]}' if m and int(m[2]) - int(m[1]) == 4 and int(m[1]) <= 80 else None
L['band'] = L.age.map(b18)
P = POP.set_index(['t', 'year', 'sex'])[B18]; NP = P.groupby(['year', 'sex']).sum(); Pa = P.groupby(['t', 'year']).sum()
out = {}
for nm, codes in (('h', ['903', '904']), ('c', ['905']), ('i', ['903'])):
    Q = L[L.cause_code.isin(codes) & L.band.notna() & L.sex.isin([MALE, FEMALE])].groupby(['year', 'sex', 'band']).value.sum().unstack()[B18]
    unk = L[L.cause_code.isin(codes) & (L.age == AGE_UNKNOWN) & L.sex.isin([MALE, FEMALE])].value.sum(); print(nm, 'sum of unknown age (excluded)', int(unk))
    R = Q / NP; E = 0
    for z in (MALE, FEMALE):
        q = P.xs(z, level='sex'); E = E + pd.Series((q.to_numpy() * R.xs(z, level='sex').loc[q.index.get_level_values('year')].to_numpy()).sum(1), index=q.index)
    Ra = Q.groupby('year').sum() / NP.groupby('year').sum(); Ea = pd.Series((Pa.to_numpy() * Ra.loc[Pa.index.get_level_values('year')].to_numpy()).sum(1), index=Pa.index)
    obs = Z[{'h': 'heart', 'c': 'cerebro', 'i': 'ihd'}[nm]]; rs = lambda e: e * obs.groupby(level='year').transform('sum').reindex(e.index) / e.groupby(level='year').transform('sum')
    print(nm, 'sum of E before rescaling / sum of observed', (E.groupby(level='year').sum() / obs.groupby(level='year').sum()).round(4).to_dict())
    out['E_' + nm] = rs(E); out['Ea_' + nm] = rs(Ea)
Z['E_heart'] = out['E_h']; Z['E_cerebro'] = out['E_c']; Z['p0_sexage'] = out['E_h'] / (out['E_h'] + out['E_c']); Z['p0_age'] = out['Ea_h'] / (out['Ea_h'] + out['Ea_c'])
Z['n_ihd'] = Z.ihd + Z.cerebro; Z['p0_ihd_sexage'] = out['E_i'] / (out['E_i'] + out['E_c'])  # definition sensitivity: ischaemic / (ischaemic + cerebrovascular)
Z['p0_crude'] = (Z.heart.groupby(level='year').transform('sum') / Z.n.groupby(level='year').transform('sum'))
print('p0_sexage range', round(Z.p0_sexage.min(), 4), round(Z.p0_sexage.max(), 4), '| p0_age', round(Z.p0_age.min(), 4), round(Z.p0_age.max(), 4), '| p0_sexage/p0_age', round((Z.p0_sexage / Z.p0_age).min(), 4), round((Z.p0_sexage / Z.p0_age).max(), 4))
print('expected heart (n x p0) sum / observed heart sum (by year)', ((Z.n * Z.p0_sexage).groupby(level='year').sum() / Z.heart.groupby(level='year').sum()).round(4).to_dict())
K = pd.read_csv(f'{H}/02_boundary/DB_229_codes.csv', dtype=str).set_index('sigungu_cd').key
for c in ['29010', '33040', '38110', '39010', '39020', '31050', '27720', '37310', '37430']:
    print(c, K.get(c), Z.loc[c][['heart', 'cerebro']].astype(int).values.tolist() if c in Z.index.get_level_values(0) else 'absent')
Z.rename_axis(['sigungu_cd', 'year']).reset_index().to_csv(f'{O}/data_checks/01_raw_cells_CIRC_E.csv', index=False, encoding='utf-8-sig')
print('saved', f'{O}/data_checks/01_raw_cells_CIRC_E.csv')
