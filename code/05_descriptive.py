"""Descriptive analysis outside the fitting kit (as in the specification, no thresholds).
1) National yearly heart share and ischaemic share (Wilson 95% CI), share of other heart disease and of ill-defined causes, logit-linear slope (quasi-binomial, 95% CI)
2) District observed/expected share odds ratio (O/E): change from 2011-13 to 2022-24, Spearman correlation of the two periods' ranks, table by quintile of the general recipient rate
Input: data_checks/01_raw_cells_CIRC_E.csv, checks/03_national_composition.csv, panel.csv (fitted rows and general recipient rate ranks only)
"""
import os, numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats
B = os.environ['WORK_DIR']; O = f'{B}/descriptive'; os.makedirs(O, exist_ok=True)
E = pd.read_csv(f'{B}/data_checks/01_raw_cells_CIRC_E.csv', encoding='utf-8-sig')
N = pd.read_csv(f'{B}/checks/03_national_composition.csv', encoding='utf-8-sig')
P = pd.read_csv(f'{B}/panel.csv')

def wilson(x, n, z=1.959963984540054):
    p = x / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return c - h, c + h

# 1) National table
nat = E.groupby('year')[['heart', 'cerebro', 'ihd', 'oth_heart']].sum().reset_index()
nat = nat.merge(N[['year', 'illdefined_R', 'total']], on='year')
rows = []
for _, r in nat.iterrows():
    n1 = r.heart + r.cerebro; n2 = r.ihd + r.cerebro
    l1, u1 = wilson(r.heart, n1); l2, u2 = wilson(r.ihd, n2); l3, u3 = wilson(r.oth_heart, r.heart); l4, u4 = wilson(r['illdefined_R'], r['total'])
    rows.append(dict(year=int(r.year), heart=int(r.heart), cerebro=int(r.cerebro), ihd=int(r.ihd), other_heart=int(r.oth_heart),
                     heart_share=r.heart/n1, heart_lo=l1, heart_hi=u1, ihd_share=r.ihd/n2, ihd_lo=l2, ihd_hi=u2,
                     otherheart_of_heart=r.oth_heart/r.heart, oh_lo=l3, oh_hi=u3,
                     illdefined_of_all=r['illdefined_R']/r['total'], ill_lo=l4, ill_hi=u4))
T1 = pd.DataFrame(rows)
T1['heart_share_diff'] = T1.heart_share.diff()
T1['step_marker'] = np.where(T1.year.between(2014, 2017), '2014-17 national steps', '')
T1.to_csv(f'{O}/T1_national_yearly_share.csv', index=False)

def slope(succ, fail, yrs):
    # Proportion + var_weights (number of trials) form: with a two-column endog, statsmodels computes the Pearson scale in proportion units, which is wrong (confirmed 12/10)
    succ = np.asarray(succ, float); n = succ + np.asarray(fail, float)
    X = sm.add_constant((np.asarray(yrs) - 2011).astype(float))
    m = sm.GLM(succ / n, X, family=sm.families.Binomial(), var_weights=n).fit(scale='X2')
    b, se = m.params[1], m.bse[1]
    return dict(or_per_year=np.exp(b), lo=np.exp(b-1.96*se), hi=np.exp(b+1.96*se), scale=m.scale)
S = []
for lab, a, bb in [('heart share (heart/(heart+cerebrovascular))', T1.heart, T1.cerebro),
                   ('IHD share (IHD/(IHD+cerebrovascular))', T1.ihd, T1.cerebro),
                   ('other heart within heart', T1.other_heart, T1.heart-T1.other_heart),
                   ('ill-defined (R00-R99) within all deaths', nat['illdefined_R'].values, (nat['total']-nat['illdefined_R']).values)]:
    S.append(dict(series=lab, **slope(np.asarray(a), np.asarray(bb), T1.year.values)))
pd.DataFrame(S).to_csv(f'{O}/T2_logit_linear_slope.csv', index=False)

# 2) District O/E share odds ratio
fit = P[['sigungu_cd', 'year']].assign(fit=1)
D = E.merge(fit, on=['sigungu_cd', 'year'], how='left'); D['fit'] = D.fit.fillna(0)
def period(df, y0, y1):
    g = df[df.year.between(y0, y1)].groupby('sigungu_cd').agg(h=('heart', 'sum'), c=('cerebro', 'sum'), Eh=('E_heart', 'sum'), Ec=('E_cerebro', 'sum'))
    g['oe_or'] = (g.h/g.c) / (g.Eh/g.Ec); return g
A = period(D, 2011, 2013); Bq = period(D, 2022, 2024)
M = A[['oe_or']].rename(columns={'oe_or': 'oe_2011_13'}).join(Bq[['oe_or']].rename(columns={'oe_or': 'oe_2022_24'}), how='inner')
M['log_change'] = np.log(M.oe_2022_24) - np.log(M.oe_2011_13)
rho, prho = stats.spearmanr(M.oe_2011_13, M.oe_2022_24)
# Quintiles of the general recipient rate: area mean over fitted rows (standardised value, only ranks are used)
gr = P.groupby('sigungu_cd')['general_recipient_rate'].mean() if 'general_recipient_rate' in P else None
if isinstance(gr, pd.DataFrame): gr = gr.iloc[:, 0]
M = M.join(gr.rename('recip_mean_z'))
M['recip_q'] = pd.qcut(M.recip_mean_z.rank(method='first'), 5, labels=['Q1 (lowest)', 'Q2', 'Q3', 'Q4', 'Q5 (highest)'])
M.to_csv(f'{O}/T3_district_OE_change.csv')
Q = M.groupby('recip_q', observed=True).agg(n=('oe_2011_13', 'size'), oe_2011_13_median=('oe_2011_13', 'median'),
                                            oe_2022_24_median=('oe_2022_24', 'median'), log_change_median=('log_change', 'median'),
                                            log_change_q1=('log_change', lambda s: s.quantile(.25)), log_change_q3=('log_change', lambda s: s.quantile(.75))).reset_index()
Q.to_csv(f'{O}/T4_recipient_quintile_OE.csv', index=False)
with open(f'{O}/00_descriptive_summary.txt', 'w') as f:
    f.write(T1.round(4).to_string(index=False) + '\n\n' + pd.DataFrame(S).round(4).to_string(index=False) + '\n\n')
    f.write(f'districts {len(M)}; Spearman rho(2011-13 vs 2022-24 O/E) = {rho:.3f} (p={prho:.2g})\n')
    f.write(f'O/E 2011-13 median {M.oe_2011_13.median():.3f} [IQR {M.oe_2011_13.quantile(.25):.3f}-{M.oe_2011_13.quantile(.75):.3f}], 2022-24 median {M.oe_2022_24.median():.3f} [IQR {M.oe_2022_24.quantile(.25):.3f}-{M.oe_2022_24.quantile(.75):.3f}]\n')
    f.write(f'median log change {M.log_change.median():.3f}, SD of log O/E: {np.log(M.oe_2011_13).std():.3f} -> {np.log(M.oe_2022_24).std():.3f}\n\n')
    f.write(Q.round(3).to_string(index=False) + '\n')
print(open(f'{O}/00_descriptive_summary.txt').read())
