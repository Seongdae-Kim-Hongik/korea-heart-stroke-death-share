"""CIRC 구성 게이트: 결과 모형과 무관한 기술 점검.
전국 연도별 (1) 심장 중 허혈성(I20-I25)·기타 심장(I26-I51) 비중, (2) 전체 사망 중 불명확 사인(R00-R99) 비중, (3) 순환계 중 심장·뇌혈관·고혈압성 비중,
(4) 전년 대비 급변(심장 몫 변화 절대값 0.015 이상) 표시, (5) 시군구 칸 결과 급변(심장 몫이 자기 중앙값 대비 ±0.20 이상, n>=50 칸) 개수."""
import os, pandas as pd, numpy as np
O=os.environ['WORK_DIR']
D=pd.read_parquet(os.environ['DEATHS_PARQUET'])
D=D[(D.C2=='00')&(D.C3_NM=='계')];D['v']=pd.to_numeric(D.DT.replace('-','0'));D['year']=D.PRD_DE.astype(int)
W=D.pivot_table(index='year',columns='C1',values='v',aggfunc='sum')
T=pd.DataFrame({'심장':W['92'],'허혈성':W['93'],'기타심장':W['94'],'뇌혈관':W['95'],'고혈압성':W['91'],'순환계':W['9'],'불명확R':W['I'],'전체':W['0']})
T['심장몫']=T.심장/(T.심장+T.뇌혈관);T['허혈성/심장']=T.허혈성/T.심장;T['불명확/전체']=T.불명확R/T.전체;T['고혈압성/순환계']=T.고혈압성/T.순환계
T['심장몫_전년차']=T.심장몫.diff();T['급변']=T.심장몫_전년차.abs()>=0.015
pd.set_option('display.width',250);print(T.round(4).to_string())
Z=pd.read_csv(f'{O}/자료대조/01_원표_칸별_CIRC_E.csv',dtype={'sigungu_cd':str});Z['p']=Z.heart/Z.n
Z['med']=Z.groupby('sigungu_cd').p.transform('median');f=(Z.n>=50)&((Z.p-Z.med).abs()>=0.20)
print('시군구 칸 급변(n>=50, |p-자기중앙값|>=0.20):',int(f.sum()));print(Z[f][['sigungu_cd','year','heart','n','p','med']].round(3).to_string(index=False))
T.round(5).to_csv(f'{O}/검증/03_전국_구성표.csv',encoding='utf-8-sig')
