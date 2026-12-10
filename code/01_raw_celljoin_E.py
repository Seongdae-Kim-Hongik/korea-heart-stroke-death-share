"""CIRC: 순환계 사인 구성(심장 질환 I20-I51 ÷ [심장 질환 + 뇌혈관 질환 I60-I69]).
원표: KOSIS DT_1B34E13(시군구·성·사인)에서 뽑은 파켓(읽기 전용).
지역 결합: 시군구 코드 대응표(사인과 무관한 지역 코드표)로만. 이름 결합 없음.
확인: 전국 합(계·남·여) = 전국 원표 DT_1B34E01(903+904, 905), 계=남+여, 92=93+94, 일반구 합=시 행, '-' 처리, 0·작은 칸, 세종·청주·창원·제주·서귀포·부천·군위.
기대 비율: 심장·뇌혈관 각각 성×18연령 간접표준화 기대 사망(전국 율 × 시군구 성·연령 인구), 연도별 실제 합에 맞춘 뒤 p0 = E_h/(E_h+E_c).
           연령만 p0, 조 p0(연도별 전국 비율)도 만든다. 결과(관측 비율)는 기대값 계산에 쓰지 않는다."""
import os, re, hashlib, unicodedata as u, numpy as np, pandas as pd
O = os.environ['WORK_DIR']; H = os.environ['PANEL_ROOT']
N = lambda s: re.sub(r'\s', '', u.normalize('NFC', str(s))); sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
PQ = os.environ['DEATHS_PARQUET']; print('파켓 SHA-256', sha(PQ))
assert sha(PQ).startswith('9f6c26f6d487')
D = pd.read_parquet(PQ); D = D[D.C1.isin(['9', '91', '92', '93', '94', '95'])].rename(columns={'C2': 'code', 'C3_NM': 'sex'})
print('사인', D.groupby(['C1', 'C1_NM']).size().to_dict())
D['year'] = D.PRD_DE.astype(int); D['dash'] = D.DT.eq('-'); D['v'] = pd.to_numeric(D.DT.replace('-', '0'), errors='raise')
X = pd.read_csv(f'{O}/코드표/KOSIS_C2_229대응.csv', dtype=str)
un = sorted(set(D.code) - set(X.kosis_code) - {c for c in D.code if len(c) == 2}); print('연결 안 된 비시도 코드', len(un), un[:20])
ex = X[X.role == '제외'].kosis_code.map(lambda c: D[D.code == c].v.sum()); print('제외 코드 값 합(0이어야)', int(ex.sum()))
M = D.merge(X[X.role != '제외'][['kosis_code', 'sigungu_cd', 'role']], left_on='code', right_on='kosis_code', how='inner')
x = M.rename(columns={'sigungu_cd': 't'})[['t', 'year', 'sex', 'C1', 'role', 'v', 'dash', 'code']]
city = x[x.role == '시군구']; full = set(zip(city.t, city.year))
use = x[(x.role == '시군구') | ~pd.Series(list(zip(x.t, x.year)), index=x.index).isin(full)]
S = use.groupby(['t', 'year', 'C1', 'sex']).v.sum().unstack(['C1', 'sex'])
print('칸 수', len(S), '| 지역', S.index.get_level_values(0).nunique())
assert len(S) == 3206
# 전국 원표 대조
L = pd.read_csv(os.environ['NATIONAL_CSV'], encoding='utf-8-sig', dtype={'cause_code': str})
L = L[(L['item'] == '사망자수') & L.year.between(2011, 2024)]
def nat(codes, sex='계', age='계'): return L[L.cause_code.isin(codes) & (L.sex == sex) & (L.age == age)].groupby('year').value.sum()
for c1, codes in (('92', ['903', '904']), ('95', ['905']), ('93', ['903']), ('9', ['9']), ('91', ['902'])):
    for sx in ('계', '남자', '여자'):
        d = (S[(c1, sx)].groupby('year').sum() - nat(codes, sx)).abs().max(); print(f'전국 대조 {c1} {sx}: 최대 차 {d}'); assert d == 0
pq_nat = D[D.code == '00'].pivot_table(index='year', columns=['C1', 'sex'], values='v', aggfunc='sum')
print('파켓 전국행 - 시군구 합(92·95 계) 최대 차', float((pq_nat[('92', '계')] - S[('92', '계')].groupby('year').sum()).abs().max()), float((pq_nat[('95', '계')] - S[('95', '계')].groupby('year').sum()).abs().max()))
for c1 in ('92', '95'):
    print(f'{c1} 계=남+여 위반', int(((S[(c1, '계')] - S[(c1, '남자')] - S[(c1, '여자')]).abs() > 0).sum()))
print('92=93+94 위반(계)', int(((S[('92', '계')] - S[('93', '계')] - S[('94', '계')]).abs() > 0).sum()))
dash = use[use.C1.isin(['92', '95'])].groupby(['t', 'year']).dash.sum(); print('"-" 행(92·95, 성 포함)', int(dash.sum()))
gu = x[(x.role == '일반구') & (x.C1 == '92') & (x.sex == '계')].groupby(['t', 'year']).v.sum(); ci = city[(city.C1 == '92') & (city.sex == '계')].groupby(['t', 'year']).v.sum().reindex(gu.index)
dd = (gu - ci).dropna(); print('일반구 합-시 행(심장, 계): 비교', len(dd), '다름', int((dd != 0).sum()), dd[dd != 0].head(12).to_dict())
Z = pd.DataFrame({'heart': S[('92', '계')], 'cerebro': S[('95', '계')], 'ihd': S[('93', '계')], 'oth_heart': S[('94', '계')], 'circ_all': S[('9', '계')], 'hypert': S[('91', '계')],
                  'heart_m': S[('92', '남자')], 'heart_f': S[('92', '여자')], 'cerebro_m': S[('95', '남자')], 'cerebro_f': S[('95', '여자')]}).astype(int)
Z['n'] = Z.heart + Z.cerebro
print('n=0 칸', int((Z.n == 0).sum()), '| n<20 칸', int((Z.n < 20).sum()), '| n<50', int((Z.n < 50).sum()), '| n 최소', int(Z.n.min()), '| 중앙값', float(Z.n.median()))
print('전국 심장 비율(연도별)', (Z.heart.groupby('year').sum() / Z.n.groupby('year').sum()).round(4).to_dict())
# 기대 비율(성×18연령 간접표준화)
POP = pd.read_csv(f'{H}/04_패널/성연령인구_229x14_v1.csv', dtype={'t': str}); B18 = [c for c in POP.columns if c not in ('t', 'year', 'sex')]
assert POP[B18].notna().all().all() and len(POP) == 3206 * 2
def b18(a):
    a = N(a)
    if a in ('0세', '1-4세'): return '0-4'
    if a in ('85-89세', '90세이상'): return '85+'
    m = re.fullmatch(r'(\d+)-(\d+)세', a); return f'{m[1]}-{m[2]}' if m and int(m[2]) - int(m[1]) == 4 and int(m[1]) <= 80 else None
L['band'] = L.age.map(b18)
P = POP.set_index(['t', 'year', 'sex'])[B18]; NP = P.groupby(['year', 'sex']).sum(); Pa = P.groupby(['t', 'year']).sum()
out = {}
for nm, codes in (('h', ['903', '904']), ('c', ['905']), ('i', ['903'])):
    Q = L[L.cause_code.isin(codes) & L.band.notna() & L.sex.isin(['남자', '여자'])].groupby(['year', 'sex', 'band']).value.sum().unstack()[B18]
    unk = L[L.cause_code.isin(codes) & (L.age == '연령미상') & L.sex.isin(['남자', '여자'])].value.sum(); print(nm, '연령미상(제외) 합', int(unk))
    R = Q / NP; E = 0
    for z in ('남자', '여자'):
        q = P.xs(z, level='sex'); E = E + pd.Series((q.to_numpy() * R.xs(z, level='sex').loc[q.index.get_level_values('year')].to_numpy()).sum(1), index=q.index)
    Ra = Q.groupby('year').sum() / NP.groupby('year').sum(); Ea = pd.Series((Pa.to_numpy() * Ra.loc[Pa.index.get_level_values('year')].to_numpy()).sum(1), index=Pa.index)
    obs = Z[{'h': 'heart', 'c': 'cerebro', 'i': 'ihd'}[nm]]; rs = lambda e: e * obs.groupby(level='year').transform('sum').reindex(e.index) / e.groupby(level='year').transform('sum')
    print(nm, '재척도 전 E 합/관측 합', (E.groupby(level='year').sum() / obs.groupby(level='year').sum()).round(4).to_dict())
    out['E_' + nm] = rs(E); out['Ea_' + nm] = rs(Ea)
Z['E_heart'] = out['E_h']; Z['E_cerebro'] = out['E_c']; Z['p0_sexage'] = out['E_h'] / (out['E_h'] + out['E_c']); Z['p0_age'] = out['Ea_h'] / (out['Ea_h'] + out['Ea_c'])
Z['n_ihd'] = Z.ihd + Z.cerebro; Z['p0_ihd_sexage'] = out['E_i'] / (out['E_i'] + out['E_c'])  # 정의 민감도: 허혈성 ÷ (허혈성 + 뇌혈관)
Z['p0_crude'] = (Z.heart.groupby(level='year').transform('sum') / Z.n.groupby(level='year').transform('sum'))
print('p0_sexage 범위', round(Z.p0_sexage.min(), 4), round(Z.p0_sexage.max(), 4), '| p0_age', round(Z.p0_age.min(), 4), round(Z.p0_age.max(), 4), '| p0_sexage/p0_age', round((Z.p0_sexage / Z.p0_age).min(), 4), round((Z.p0_sexage / Z.p0_age).max(), 4))
print('기대 심장(n×p0) 합/관측 심장 합(연도별)', ((Z.n * Z.p0_sexage).groupby(level='year').sum() / Z.heart.groupby(level='year').sum()).round(4).to_dict())
K = pd.read_csv(f'{H}/02_경계/DB_229코드.csv', dtype=str).set_index('sigungu_cd').key
for c in ['29010', '33040', '38110', '39010', '39020', '31050', '27720', '37310', '37430']:
    print(c, K.get(c), Z.loc[c][['heart', 'cerebro']].astype(int).values.tolist() if c in Z.index.get_level_values(0) else '없음')
Z.rename_axis(['sigungu_cd', 'year']).reset_index().to_csv(f'{O}/자료대조/01_원표_칸별_CIRC_E.csv', index=False, encoding='utf-8-sig')
print('저장', f'{O}/자료대조/01_원표_칸별_CIRC_E.csv')
