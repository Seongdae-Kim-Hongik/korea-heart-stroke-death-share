# CIRC: builds the input panel, VIFs, model list and config. No fitting. The outcome (heart) is not used for VIFs or variable selection.
# Outcome = heart disease deaths (I20-I51); trials = heart + cerebrovascular (I60-I69) deaths. Expected share p0 = heart share from sex x age indirectly standardised expected deaths (yearly national rates).
import os, json, csv, hashlib, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; H = os.environ["PANEL_DIR"] + "/"; sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
assert sha(H + "common_covariates_v2.csv").startswith("adec47ba64bace12") and sha(H + "common_covariates_v2_cell_status.csv").startswith("40e2de1b5d6d4c4d")
V = pd.read_csv(H + "common_covariates_v2.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str}); F = pd.read_csv(H + "common_covariates_v2_cell_status.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str})
D = pd.read_csv(R + "data_checks/01_raw_cells_CIRC_E.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str})[["sigungu_cd", "year", "heart", "cerebro", "n", "ihd", "n_ihd", "p0_sexage", "p0_age", "p0_crude", "p0_ihd_sexage"]]
A = pd.read_csv(R + "area_map_229.csv", dtype={"sigungu_cd": str})[["sigungu_cd", "area"]]
P = V.merge(D, on=["sigungu_cd", "year"], validate="one_to_one").merge(A, on="sigungu_cd", validate="many_to_one").sort_values(["year", "area"]).reset_index(drop=True)
assert len(P) == 3206 and P.n.notna().all() and (P.n > 0).all() and (P.heart <= P.n).all()
# Area keys ("province|district") exactly as in the key column of the covariate panel; they must match that file, so they stay in Korean.
KEY_GONGJU, KEY_SEJONG, KEY_CHEONGJU, KEY_ULLEUNG, KEY_ONGJIN = "충청남도|공주시", "세종시|세종시", "충청북도|청주시", "경상북도|울릉군", "인천시|옹진군"   # Gongju, Sejong, Cheongju, Ulleung, Ongjin
lg = lambda p: np.log(p / (1 - p))
CTL = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_autonomy", "pop80_share"]
LEV = ["smoking_rate", "high_risk_drinking", "obesity_rate", "walking_rate", "screening_uptake", "general_recipient_rate", "university_graduate_share", "general_hosp_per100k"]
TRD = ["urban_population_share", "general_recipient_rate", "university_graduate_share", "pop80_share"]   # area characteristics used to look at differences in the speed of composition shift
ALT = ["monthly_drinking_rate", "moderate_pa_rate", "total_recipient_rate_2013_2024", "university_level_share_incl_enrolled", "university_graduate_share_each", "university_graduate_share_fixed2015", "fires_per_10000", "living_alone_elderly"]
b = P.excluded == 0; assert b.sum() == 3200
def vif(X): X = X.values.astype(float); assert np.isfinite(X).all(), "blank cell"; return np.diag(np.linalg.inv(np.corrcoef(X, rowvar=False)))
Q = P[["sigungu_cd", "key", "area", "year", "heart", "cerebro", "n", "ihd", "n_ihd"]].copy(); Q["off_ihd"] = lg(P.p0_ihd_sexage)
Q["off_sexage"] = lg(P.p0_sexage); Q["off_age"] = lg(P.p0_age); Q["off_crude"] = lg(P.p0_crude); meta = []
for v in LEV + CTL + ALT:
    x = P[v].astype(float); ok = b & x.notna(); Q[v] = (x - x[ok].mean()) / x[ok].std(ddof=0); fl = F[F.variable == v].merge(P[["sigungu_cd", "year", "excluded"]], on=["sigungu_cd", "year"]); fl = fl[fl.excluded == 0].flag.value_counts().to_dict()
    meta.append(dict(variable=v, n_with_value=int(ok.sum()), n_blank=int((b & x.isna()).sum()), mean=x[ok].mean(), sd=x[ok].std(ddof=0), cell_status=json.dumps(fl, ensure_ascii=False)))
tc = (Q.year - 2017.5) / 10   # per 10 years
for v in TRD:   # area mean (base rows, 2011–2024) re-standardised, times time: does a higher area level mean the heart share rose faster (+) or slower (-) than expected
    m = Q[v].where(b).groupby(Q.sigungu_cd).transform("mean"); mz = (m - m[b].mean()) / m[b].std(ddof=0); Q[v + "_xt"] = mz * tc
    m0 = Q[v].where(b & (Q.year <= 2013)).groupby(Q.sigungu_cd).transform("mean"); m0 = m0.fillna(Q[v].where(b & (Q.year <= 2015)).groupby(Q.sigungu_cd).transform("mean"))
    m0z = (m0 - m0[b].mean()) / m0[b].std(ddof=0); Q[v + "_xt0"] = m0z * tc   # alternative: baseline value from 2011–2013 (up to 2015 if missing)
XT = [v + "_xt" for v in TRD]
for v in LEV:
    m = Q[v].where(b).groupby(Q.sigungu_cd).transform("mean"); Q[v + "_b"] = m; Q[v + "_w"] = Q[v] - m
sd = Q.sigungu_cd.str[:2]; Q["sido_year"] = pd.factorize(sd + "_" + Q.year.astype(str), sort=True)[0] + 1
y, k = Q.year, Q.key
RW = {"fit": b, "r_2016_24": y >= 2016, "r_2011_20": y <= 2020, "r_w1": y <= 2015, "r_w2": y.between(2016, 2019), "r_w3": y >= 2020, "r_x2020_21": ~y.isin([2020, 2021]),
      "r_from2013": P.total_recipient_rate_2013_2024.notna(), "r_xjeju": sd != "39", "r_xgongju11": ~((k == KEY_GONGJU) & (y == 2011)),
      "r_xsejong1314": ~((k == KEY_SEJONG) & y.isin([2013, 2014])), "r_xboundary": ~k.isin([KEY_SEJONG, KEY_CHEONGJU, KEY_GONGJU]), "r_xisland": ~k.isin([KEY_ULLEUNG, KEY_ONGJIN]),
      "r_n20": P.n >= 20}
for t in range(2011, 2025): RW["r_drop%d" % t] = y != t
for nm, z in RW.items(): Q[nm] = (b & z).astype(int)
cur = LEV + CTL + XT; drop = []; VF = []
while True:
    v = pd.Series(vif(Q.loc[b, cur]), cur); VF += [dict(step=len(drop), model="main_candidate", variable=a, VIF=x) for a, x in v.items()]
    if v.max() <= 10: break
    drop.append(v.idxmax()); cur.remove(v.idxmax())
HYP = [v for v in LEV + XT if v in cur]; CT = [v for v in CTL if v in cur]; base = HYP + CT; L = []
def add(id, batch, group, role, vars=None, fam="betabinomial", off="off_sexage", st="main", rows="fit", cpo=0, note="", y="heart", nt="n"):
    L.append([id, batch, group, role, fam, y, "", nt, off, ";".join(vars or base), st, "g593", rows, cpo, 1, 0, note])
sw = lambda a, c, vs=None: [c if v == a else v for v in (vs or base)]
add("MAIN", "main", "", "main", cpo=1, note="Beta-binomial, trials = heart + cerebrovascular deaths, offset = logit(sex-age standardised expected heart share), 8 level + 4 trend-interaction + 5 control variables, effects are odds ratios")
add("LIK_binomial", "lik", "", "likelihood_comparison", fam="binomial", note="WAIC comparison only"); add("LIK_binomial_olre", "lik", "", "likelihood_comparison", fam="binomial", st="typeI", note="WAIC comparison only (cell-level iid)")
for s in ("typeI", "KH2", "KH3", "KH4", "icar", "iid", "nospatial", "rw2", "ar1", "sidoyear", "pcA", "pcB", "pcC"): add("STR_" + s, "structure", "structure", "structure", st=s)
for i, r, n in (("S_2016_2024", "r_2016_24", "2016–2024"), ("S_2011_2020", "r_2011_20", "2011–2020 (checks possible classification change after 2021)"), ("S_x2020_21", "r_x2020_21", "2020 and 2021 excluded"),
                ("S_xjeju", "r_xjeju", "Two Jeju cities excluded (fiscal autonomy is a province value)"), ("S_xgongju2011", "r_xgongju11", "Gongju 2011 excluded"), ("S_xsejong1314", "r_xsejong1314", "Sejong 2013 and 2014 excluded"),
                ("S_xboundary", "r_xboundary", "Sejong, Cheongju and Gongju excluded entirely"), ("S_xisland", "r_xisland", "Ulleung and Ongjin excluded (small numbers)"), ("S_n20", "r_n20", "Cells with fewer than 20 trials excluded")): add(i, "sens", "sensitivity", "sensitivity", rows=r, note=n)
add("S_off_age", "sens", "sensitivity", "sensitivity", off="off_age", note="Expected share standardised for age only"); add("S_off_crude", "sens", "sensitivity", "sensitivity", off="off_crude", note="Unstandardised expected share (yearly national proportion)")
for t in range(2011, 2025): add("Y_drop%d" % t, "dropyear", "drop_year", "sensitivity", rows="r_drop%d" % t, note="%d excluded" % t)
def alt(i, v, rows="fit", note=""): add(i, "alt", "alternative", "alternative", vars=v, rows=rows, note=note)
alt("A_xt_baseline", [v + "0" if v in XT else v for v in base], note="Trend interactions at the 2011–2013 baseline value")
alt("A_monthly_drinking", sw("high_risk_drinking", "monthly_drinking_rate"), note="High-risk drinking replaced by monthly drinking")
alt("A_total_recipient", sw("general_recipient_rate", "total_recipient_rate_2013_2024"), "r_from2013", "Total recipient rate (2013–2024); trend term keeps the general recipient rate")
for i, v in (("A_edu_enrolled", "university_level_share_incl_enrolled"), ("A_edu_each", "university_graduate_share_each"), ("A_edu_fixed2015", "university_graduate_share_fixed2015")): alt(i, sw("university_graduate_share", v), note="Education definition changed (level term only)")
alt("A_moderate_pa", sw("walking_rate", "moderate_pa_rate"), note="Walking replaced by moderate physical activity"); alt("A_no_screen", [v for v in base if v != "screening_uptake"], note="Screening uptake excluded"); alt("A_no_hosp", [v for v in base if v != "general_hosp_per100k"], note="General hospitals excluded")
alt("A_no_pop80", [v for v in base if v not in ("pop80_share",)], note="Level term for age 80 and over excluded (age is in the expected share; trend term kept)")
alt("A_alone_added", base + ["living_alone_elderly"], "r_xsejong1314", "Elderly living alone added (Sejong 2013 and 2014 blanks excluded)")
add("NC_fires", "negcontrol", "", "negative_control", vars=base + ["fires_per_10000"], note="Fire incidence added (negative-control exposure)")
add("D_ihd", "definition", "", "sensitivity", off="off_ihd", y="ihd", nt="n_ihd", note="Definition sensitivity: ischaemic (I20-I25) / (ischaemic + cerebrovascular); other heart disease (I26-I51, including heart failure) excluded (not part of the count decision)")
add("D_ihd_sidoyear", "definition", "", "sensitivity", off="off_ihd", y="ihd", nt="n_ihd", st="sidoyear", note="Definition sensitivity + province x year effects (absorbs province-level changes in diagnostic practice; not part of the count decision)")
add("A_level_only", "noxt", "", "sensitivity", vars=[v for v in base if v not in XT], note="Level model without trend interactions (not part of the count decision)")
for i, r in (("W1_2011_15", "r_w1"), ("W2_2016_19", "r_w2"), ("W3_2020_24", "r_w3")): add(i, "window", "", "sensitivity", vars=[v for v in base if v not in XT], rows=r, note="Period-specific level model (not part of the count decision)")
add("WB_within_between", "within", "", "sensitivity", vars=[v + s for v in HYP if v in LEV for s in ("_b", "_w")] + [v for v in HYP if v in XT] + CT, note="Level hypothesis variables split into between- and within-area parts (not part of the count decision)")
seen = set()
for m in L:
    vs = tuple(m[9].split(";")); r = m[12]
    if (vs, r) in seen: continue
    seen.add((vs, r)); X = Q.loc[Q[r] == 1, list(vs)]; bad = [c for c in vs if X[c].isna().any()]; assert not bad, (m[0], bad); VF += [dict(step="", model=m[0], variable=a, VIF=x) for a, x in zip(vs, vif(X))]
VF = pd.DataFrame(VF); VF.to_csv(R + "data_checks/20_VIF.csv", index=False, encoding="utf-8-sig"); pd.DataFrame(meta).to_csv(R + "data_checks/21_variable_cell_status.csv", index=False, encoding="utf-8-sig")
Q.to_csv(R + "panel.csv", index=False, encoding="utf-8")
with open(R + "models.csv", "w", encoding="utf-8", newline="") as o: w = csv.writer(o); w.writerow("id,batch,group,role,family,y,ecol,ntcol,offcol,vars,struct,graph,rows,cpo,need_waic,timeout,note".split(",")); w.writerows(L)
gd = {}
for m in L:
    if m[2]: gd[m[2]] = gd.get(m[2], 0) + 1
json.dump(dict(ho="36", mock=False, panel="panel.csv", models="models.csv", area_map="area_map_229.csv", graphs={"g593": "graph_593.graph"}, n_area=229, year_start=2011, n_time=14, base_rows="fit", base_n_rows=3200, main_id="MAIN",
               hyp_vars=HYP, control_vars=CT, group_denominators=gd, criteria={"credible_same_min": [75, 100], "same_direction_min": [95, 100]},
               extra_files=["00_spec_frozen.md", "data_checks/01_raw_cells_CIRC_E.csv", "data_checks/20_VIF.csv", "data_checks/21_variable_cell_status.csv", "code/01_raw_celljoin_E.py", "code/02_panel_spec.py"]), open(R + "config.json", "w"), ensure_ascii=False, indent=1)
print("variables dropped by VIF:", drop); z = VF[VF.model == "main_candidate"]; print(z[z.step == z.step.max()][["variable", "VIF"]].round(2).to_string(index=False))
t = VF[(VF.model != "main_candidate") & (VF.VIF > 10)]; print("VIF>10 in other models:", t[["model", "variable", "VIF"]].round(1).values.tolist())
print("models", len(L), gd); print({r: int(Q[r].sum()) for r in RW if not r.startswith("r_drop")})
print(pd.DataFrame(meta)[["variable", "n_blank", "cell_status"]].to_string(index=False))
