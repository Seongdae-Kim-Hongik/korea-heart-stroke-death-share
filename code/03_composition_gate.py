"""CIRC composition gate: descriptive checks independent of the outcome models.
National yearly: (1) share of ischaemic (I20-I25) and other heart disease (I26-I51) within heart disease, (2) share of ill-defined causes (R00-R99) among all deaths,
(3) share of heart, cerebrovascular and hypertensive disease within circulatory deaths,
(4) flag for abrupt change (absolute year-on-year change in the heart share of 0.015 or more),
(5) count of district-cell outcome jumps (heart share differs from the district's own median by 0.20 or more, cells with n>=50)."""
import os, pandas as pd, numpy as np
ALL='계'  # KOSIS sex label for both sexes (total); must match the source file
O=os.environ['WORK_DIR']
D=pd.read_parquet(os.environ['DEATHS_PARQUET'])
D=D[(D.C2=='00')&(D.C3_NM==ALL)];D['v']=pd.to_numeric(D.DT.replace('-','0'));D['year']=D.PRD_DE.astype(int)
W=D.pivot_table(index='year',columns='C1',values='v',aggfunc='sum')
T=pd.DataFrame({'heart':W['92'],'ischaemic':W['93'],'other_heart':W['94'],'cerebro':W['95'],'hypertensive':W['91'],'circulatory':W['9'],'illdefined_R':W['I'],'total':W['0']})
T['heart_share']=T.heart/(T.heart+T.cerebro);T['ischaemic_over_heart']=T.ischaemic/T.heart;T['illdefined_over_total']=T.illdefined_R/T.total;T['hypertensive_over_circulatory']=T.hypertensive/T.circulatory
T['heart_share_prev_year_diff']=T.heart_share.diff();T['jump']=T.heart_share_prev_year_diff.abs()>=0.015
pd.set_option('display.width',250);print(T.round(4).to_string())
Z=pd.read_csv(f'{O}/data_checks/01_raw_cells_CIRC_E.csv',dtype={'sigungu_cd':str});Z['p']=Z.heart/Z.n
Z['med']=Z.groupby('sigungu_cd').p.transform('median');f=(Z.n>=50)&((Z.p-Z.med).abs()>=0.20)
print('district-cell jumps (n>=50, |p - own median|>=0.20):',int(f.sum()));print(Z[f][['sigungu_cd','year','heart','n','p','med']].round(3).to_string(index=False))
T.round(5).to_csv(f'{O}/checks/03_national_composition.csv',encoding='utf-8-sig')
