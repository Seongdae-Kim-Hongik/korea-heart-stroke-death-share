# CIRC: 입력 패널, VIF, 모형 목록, 설정을 만든다. 적합 없음. 결과변수(heart)는 VIF와 변수 선택에 쓰지 않는다.
# 결과 = 심장 질환 사망(I20-I51), 시행 수 = 심장 + 뇌혈관(I60-I69) 사망. 기대 비율 p0 = 성×연령 간접표준화 기대 사망으로 만든 심장 몫(연도별 전국 율).
import os, json, csv, hashlib, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; H = os.environ["PANEL_DIR"] + "/"; sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
assert sha(H + "공용공변량_v2.csv").startswith("adec47ba64bace12") and sha(H + "공용공변량_v2_칸상태.csv").startswith("40e2de1b5d6d4c4d")
V = pd.read_csv(H + "공용공변량_v2.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str}); F = pd.read_csv(H + "공용공변량_v2_칸상태.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str})
D = pd.read_csv(R + "자료대조/01_원표_칸별_CIRC_E.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str})[["sigungu_cd", "year", "heart", "cerebro", "n", "ihd", "n_ihd", "p0_sexage", "p0_age", "p0_crude", "p0_ihd_sexage"]]
A = pd.read_csv(R + "area_map_229.csv", dtype={"sigungu_cd": str})[["sigungu_cd", "area"]]
P = V.merge(D, on=["sigungu_cd", "year"], validate="one_to_one").merge(A, on="sigungu_cd", validate="many_to_one").sort_values(["year", "area"]).reset_index(drop=True)
assert len(P) == 3206 and P.n.notna().all() and (P.n > 0).all() and (P.heart <= P.n).all()
lg = lambda p: np.log(p / (1 - p))
CTL = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_autonomy", "pop80_share"]
LEV = ["smoking_rate", "high_risk_drinking", "obesity_rate", "walking_rate", "screening_uptake", "general_recipient_rate", "university_graduate_share", "general_hosp_per100k"]
TRD = ["urban_population_share", "general_recipient_rate", "university_graduate_share", "pop80_share"]   # 구성 이동 속도 차이를 보는 지역 특성
ALT = ["monthly_drinking_rate", "moderate_pa_rate", "total_recipient_rate_2013_2024", "university_level_share_incl_enrolled", "university_graduate_share_each", "university_graduate_share_fixed2015", "fires_per_10000", "living_alone_elderly"]
b = P.excluded == 0; assert b.sum() == 3200
def vif(X): X = X.values.astype(float); assert np.isfinite(X).all(), "빈칸"; return np.diag(np.linalg.inv(np.corrcoef(X, rowvar=False)))
Q = P[["sigungu_cd", "key", "area", "year", "heart", "cerebro", "n", "ihd", "n_ihd"]].copy(); Q["off_ihd"] = lg(P.p0_ihd_sexage)
Q["off_sexage"] = lg(P.p0_sexage); Q["off_age"] = lg(P.p0_age); Q["off_crude"] = lg(P.p0_crude); meta = []
for v in LEV + CTL + ALT:
    x = P[v].astype(float); ok = b & x.notna(); Q[v] = (x - x[ok].mean()) / x[ok].std(ddof=0); fl = F[F.variable == v].merge(P[["sigungu_cd", "year", "excluded"]], on=["sigungu_cd", "year"]); fl = fl[fl.excluded == 0].flag.value_counts().to_dict()
    meta.append(dict(변수=v, 값있는_행=int(ok.sum()), 빈칸_행=int((b & x.isna()).sum()), 평균=x[ok].mean(), 표준편차=x[ok].std(ddof=0), 칸상태=json.dumps(fl, ensure_ascii=False)))
tc = (Q.year - 2017.5) / 10   # 10년당
for v in TRD:   # 지역 평균(기준 행, 2011–2024)을 다시 표준화한 값 × 시간: 지역 수준이 높을수록 심장 몫이 기대보다 빨리(+) / 느리게(−) 늘었는지
    m = Q[v].where(b).groupby(Q.sigungu_cd).transform("mean"); mz = (m - m[b].mean()) / m[b].std(ddof=0); Q[v + "_xt"] = mz * tc
    m0 = Q[v].where(b & (Q.year <= 2013)).groupby(Q.sigungu_cd).transform("mean"); m0 = m0.fillna(Q[v].where(b & (Q.year <= 2015)).groupby(Q.sigungu_cd).transform("mean"))
    m0z = (m0 - m0[b].mean()) / m0[b].std(ddof=0); Q[v + "_xt0"] = m0z * tc   # 대안: 2011–2013년(없으면 2015년까지) 기준값
XT = [v + "_xt" for v in TRD]
for v in LEV:
    m = Q[v].where(b).groupby(Q.sigungu_cd).transform("mean"); Q[v + "_b"] = m; Q[v + "_w"] = Q[v] - m
sd = Q.sigungu_cd.str[:2]; Q["sido_year"] = pd.factorize(sd + "_" + Q.year.astype(str), sort=True)[0] + 1
y, k = Q.year, Q.key
RW = {"fit": b, "r_2016_24": y >= 2016, "r_2011_20": y <= 2020, "r_w1": y <= 2015, "r_w2": y.between(2016, 2019), "r_w3": y >= 2020, "r_x2020_21": ~y.isin([2020, 2021]),
      "r_from2013": P.total_recipient_rate_2013_2024.notna(), "r_xjeju": sd != "39", "r_xgongju11": ~((k == "충청남도|공주시") & (y == 2011)),
      "r_xsejong1314": ~((k == "세종시|세종시") & y.isin([2013, 2014])), "r_xboundary": ~k.isin(["세종시|세종시", "충청북도|청주시", "충청남도|공주시"]), "r_xisland": ~k.isin(["경상북도|울릉군", "인천시|옹진군"]),
      "r_n20": P.n >= 20}
for t in range(2011, 2025): RW["r_drop%d" % t] = y != t
for nm, z in RW.items(): Q[nm] = (b & z).astype(int)
cur = LEV + CTL + XT; drop = []; VF = []
while True:
    v = pd.Series(vif(Q.loc[b, cur]), cur); VF += [dict(단계=len(drop), 모형="주모형 후보", 변수=a, VIF=x) for a, x in v.items()]
    if v.max() <= 10: break
    drop.append(v.idxmax()); cur.remove(v.idxmax())
HYP = [v for v in LEV + XT if v in cur]; CT = [v for v in CTL if v in cur]; base = HYP + CT; L = []
def add(id, batch, group, role, vars=None, fam="betabinomial", off="off_sexage", st="main", rows="fit", cpo=0, note="", y="heart", nt="n"):
    L.append([id, batch, group, role, fam, y, "", nt, off, ";".join(vars or base), st, "g593", rows, cpo, 1, 0, note])
sw = lambda a, c, vs=None: [c if v == a else v for v in (vs or base)]
add("MAIN", "main", "", "주모형", cpo=1, note="베타이항, 시행=심장+뇌혈관 사망, offset=logit(성·연령 표준화 기대 심장 몫), 수준 8 + 추세 상호작용 4 + 통제 5, 효과는 오즈비")
add("LIK_binomial", "lik", "", "비교용 우도", fam="binomial", note="WAIC 비교만"); add("LIK_binomial_olre", "lik", "", "비교용 우도", fam="binomial", st="typeI", note="WAIC 비교만(칸 iid)")
for s in ("typeI", "KH2", "KH3", "KH4", "icar", "iid", "nospatial", "rw2", "ar1", "sidoyear", "pcA", "pcB", "pcC"): add("STR_" + s, "structure", "구조", "구조", st=s)
for i, r, n in (("S_2016_2024", "r_2016_24", "2016–2024년"), ("S_2011_2020", "r_2011_20", "2011–2020년(2021년 이후 분류 변경 가능성 점검)"), ("S_x2020_21", "r_x2020_21", "2020·2021년 제외"),
                ("S_xjeju", "r_xjeju", "제주 두 시 제외(재정자주도가 도 값)"), ("S_xgongju2011", "r_xgongju11", "공주 2011년 제외"), ("S_xsejong1314", "r_xsejong1314", "세종 2013·2014년 제외"),
                ("S_xboundary", "r_xboundary", "세종·청주·공주 전체 제외"), ("S_xisland", "r_xisland", "울릉·옹진 제외(작은 수)"), ("S_n20", "r_n20", "시행 수 20 미만 칸 제외")): add(i, "sens", "민감도", "민감도", rows=r, note=n)
add("S_off_age", "sens", "민감도", "민감도", off="off_age", note="연령만 표준화한 기대 몫"); add("S_off_crude", "sens", "민감도", "민감도", off="off_crude", note="표준화하지 않은 기대 몫(연도별 전국 비율)")
for t in range(2011, 2025): add("Y_drop%d" % t, "dropyear", "연도제외", "민감도", rows="r_drop%d" % t, note="%d년 제외" % t)
def alt(i, v, rows="fit", note=""): add(i, "alt", "대안", "대안", vars=v, rows=rows, note=note)
alt("A_xt_baseline", [v + "0" if v in XT else v for v in base], note="추세 상호작용을 2011–2013년 기준값으로")
alt("A_monthly_drinking", sw("high_risk_drinking", "monthly_drinking_rate"), note="고위험음주를 월간음주로")
alt("A_total_recipient", sw("general_recipient_rate", "total_recipient_rate_2013_2024"), "r_from2013", "전체 수급률(2013–2024년), 추세항은 일반수급자율 유지")
for i, v in (("A_edu_enrolled", "university_level_share_incl_enrolled"), ("A_edu_each", "university_graduate_share_each"), ("A_edu_fixed2015", "university_graduate_share_fixed2015")): alt(i, sw("university_graduate_share", v), note="교육 정의 변경(수준항만)")
alt("A_moderate_pa", sw("walking_rate", "moderate_pa_rate"), note="걷기를 중강도 신체활동으로"); alt("A_no_screen", [v for v in base if v != "screening_uptake"], note="검진 수검률 제외"); alt("A_no_hosp", [v for v in base if v != "general_hosp_per100k"], note="종합병원 제외")
alt("A_no_pop80", [v for v in base if v not in ("pop80_share",)], note="80세 이상 수준항 제외(기대 몫에 연령 반영, 추세항은 유지)")
alt("A_alone_added", base + ["living_alone_elderly"], "r_xsejong1314", "독거노인 추가(세종 2013·2014 빈칸 제외)")
add("NC_fires", "negcontrol", "", "음성대조", vars=base + ["fires_per_10000"], note="화재 발생률 추가(음성대조 노출)")
add("D_ihd", "definition", "", "민감도", off="off_ihd", y="ihd", nt="n_ihd", note="정의 민감도: 허혈성(I20-I25) ÷ (허혈성 + 뇌혈관), 기타 심장(I26-I51, 심부전 포함) 제외(개수 판정에 넣지 않음)")
add("D_ihd_sidoyear", "definition", "", "민감도", off="off_ihd", y="ihd", nt="n_ihd", st="sidoyear", note="정의 민감도 + 시도×연도 효과(시도 단위 진단 관행 변화 흡수, 개수 판정에 넣지 않음)")
add("A_level_only", "noxt", "", "민감도", vars=[v for v in base if v not in XT], note="추세 상호작용 없는 수준 모형(개수 판정에 넣지 않음)")
for i, r in (("W1_2011_15", "r_w1"), ("W2_2016_19", "r_w2"), ("W3_2020_24", "r_w3")): add(i, "window", "", "민감도", vars=[v for v in base if v not in XT], rows=r, note="구간별 수준 모형(개수 판정에 넣지 않음)")
add("WB_within_between", "within", "", "민감도", vars=[v + s for v in HYP if v in LEV for s in ("_b", "_w")] + [v for v in HYP if v in XT] + CT, note="수준 가설 변수를 지역 간·내로 나눔(개수 판정에 넣지 않음)")
seen = set()
for m in L:
    vs = tuple(m[9].split(";")); r = m[12]
    if (vs, r) in seen: continue
    seen.add((vs, r)); X = Q.loc[Q[r] == 1, list(vs)]; bad = [c for c in vs if X[c].isna().any()]; assert not bad, (m[0], bad); VF += [dict(단계="", 모형=m[0], 변수=a, VIF=x) for a, x in zip(vs, vif(X))]
VF = pd.DataFrame(VF); VF.to_csv(R + "자료대조/20_VIF.csv", index=False, encoding="utf-8-sig"); pd.DataFrame(meta).to_csv(R + "자료대조/21_변수_칸상태.csv", index=False, encoding="utf-8-sig")
Q.to_csv(R + "panel.csv", index=False, encoding="utf-8")
with open(R + "models.csv", "w", encoding="utf-8", newline="") as o: w = csv.writer(o); w.writerow("id,batch,group,role,family,y,ecol,ntcol,offcol,vars,struct,graph,rows,cpo,need_waic,timeout,note".split(",")); w.writerows(L)
gd = {}
for m in L:
    if m[2]: gd[m[2]] = gd.get(m[2], 0) + 1
json.dump(dict(ho="36", mock=False, panel="panel.csv", models="models.csv", area_map="area_map_229.csv", graphs={"g593": "graph_593.graph"}, n_area=229, year_start=2011, n_time=14, base_rows="fit", base_n_rows=3200, main_id="MAIN",
               hyp_vars=HYP, control_vars=CT, group_denominators=gd, criteria={"credible_same_min": [75, 100], "same_direction_min": [95, 100]},
               extra_files=["00_사양_고정.md", "자료대조/01_원표_칸별_CIRC_E.csv", "자료대조/20_VIF.csv", "자료대조/21_변수_칸상태.csv", "코드/01_raw_celljoin_E.py", "코드/02_panel_spec.py"]), open(R + "config.json", "w"), ensure_ascii=False, indent=1)
print("VIF로 뺀 변수:", drop); z = VF[VF.모형 == "주모형 후보"]; print(z[z.단계 == z.단계.max()][["변수", "VIF"]].round(2).to_string(index=False))
t = VF[(VF.모형 != "주모형 후보") & (VF.VIF > 10)]; print("다른 모형의 VIF>10:", t[["모형", "변수", "VIF"]].round(1).values.tolist())
print("모형", len(L), gd); print({r: int(Q[r].sum()) for r in RW if not r.startswith("r_drop")})
print(pd.DataFrame(meta)[["변수", "빈칸_행", "칸상태"]].to_string(index=False))
