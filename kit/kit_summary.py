# Summary: python3 -I kit_summary.py <study folder>   runs once, only when the completeness check passes and permission (summary) exists. Prints no values; saves to summary/.
#  Decisions use unrounded log coefficients and integer counts. Denominators were frozen before fitting. IRRs are not rounded either.
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kit_common import *
import kit_check
root = os.path.abspath(sys.argv[1]); C = config(root); J = lambda f: os.path.join(root, f)
if not os.path.isfile(J(DONE)): die(97, "no completion record")
bad, z = kit_check.complete(root, C)
if bad or z != kit_check.js(J(DONE)): die(97, "completion record differs from the current state")
if not C["mock"]: allowed(root, "summary", sha(J(DONE)))
if os.path.exists(J("summary")): die(94, "already summarised")
M = rd(J(FROZEN[0])); OK = {m["id"] for m in M if z["status"][m["id"]]["status"] == "OK"}; main = C["main_id"]; crit = C["criteria"]
X = {i: {r["variable"]: {k: float(r[k]) for k in ("mean", "sd", "lo", "hi")} for r in rd(J("results/%s/fixed.csv" % i))} for i in OK}
sign = lambda v: (v > 0) - (v < 0)
S0 = {v: sign(X[main][v]["mean"]) for v in X[main]}
def row(i, v):   # a variable absent from the main model (e.g. alternative definitions) gets no direction comparison and is left blank
    x = X[i][v]; return dict(x, credible=int(credible(x["lo"], x["hi"])), same_direction=int(S0[v] != 0 and sign(x["mean"]) == S0[v]) if v in S0 else "", irr=math.exp(x["mean"]), irr_lo=math.exp(x["lo"]), irr_hi=math.exp(x["hi"]))
R = [dict(id=m["id"], role=m["role"], group=m["group"], variable=v, **row(m["id"], v)) for m in M if m["id"] in OK for v in m["vars"].split(";")]
B = []
for r0 in rd(J(FROZEN[2])):
    g, v, n = r0["group"], r0["variable"], int(r0["n_models"]); q = [r for r in R if r["group"] == g and r["variable"] == v]
    if len(q) != n: die(97, "%s %s: model count differs from the frozen denominator" % (g, v))
    c = sum(r["credible"] for r in q); s = sum(r["same_direction"] for r in q); k = sum(r["credible"] * r["same_direction"] for r in q)
    B.append(dict(group=g, variable=v, n_models=n, n_credible=c, n_same_direction=s, n_credible_same=k, n_credible_not_same=c - k, main_credible=row(main, v)["credible"],
                  meets="not applicable" if n == 0 else int(judge(k, n, crit["credible_same_min"]) and judge(s, n, crit["same_direction_min"]))))
W = []
for m in M:
    i = m["id"]; f = rd(J("results/%s/fit.csv" % i))[0] if i in OK else dict(waic="", p_eff="")
    W.append(dict(id=i, role=m["role"], family=m["family"], struct=m["struct"], rows=m["rows"], waic=f["waic"], p_eff=f["p_eff"], status="success" if i in OK else "fit failed: " + z["status"][i]["reason"], safe_lines=z["status"][i]["safe_lines"]))
Q = []
for m in M:   # leave-one-out predictive CPO and discrete-corrected PIT (PIT - CPO/2). Cells where the computation failed are not refitted; only counted
    if m["cpo"] != "1" or m["id"] not in OK: continue
    fl = lambda t: float(t) if t not in ("NA", "NaN", "") else math.nan
    c = [(fl(r["cpo"]), fl(r["pit"]), fl(r["failure"])) for r in rd(J("results/%s/cpo.csv" % m["id"]))]
    good = [(a, b) for a, b, f in c if math.isfinite(a) and a > 0 and math.isfinite(b) and f == 0]; u = [min(max(b - a / 2, 0.0), 1.0) for a, b in good]
    Q.append(dict(id=m["id"], n_rows=len(c), n_used=len(good), n_failure_or_missing=len(c) - len(good), mean_neg_log_cpo=-sum(math.log(a) for a, _ in good) / len(good) if good else "", **{"pit_bin%02d" % (b + 1): sum(min(int(t * 10), 9) == b for t in u) for b in range(10)}))
os.mkdir(J("summary")); cols = lambda r: list(r[0])
wr(J("summary/main_model.csv"), [r for r in R if r["id"] == main], cols(R)); wr(J("summary/coefficients_by_model.csv"), R, cols(R))
if B: wr(J("summary/robustness_counts.csv"), B, cols(B))
wr(J("summary/fit_all.csv"), W, cols(W)); wr(J("summary/likelihood_comparison.csv"), [w for w in W if w["id"] == main or w["role"] == LIK], cols(W))
wr(J("summary/predictive_check_CPO_PIT.csv"), Q, cols(Q))
print("summary saved: %d models (%d ok), %d decision rows. Values are not printed" % (len(M), len(OK), len(B)))
