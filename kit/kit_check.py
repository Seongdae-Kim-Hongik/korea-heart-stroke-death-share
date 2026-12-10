# Check: python3 -I kit_check.py <study folder> shape|freeze <n hyperparameters>|complete   prints no coefficients or WAIC (fixed effects are only checked to be finite).
#  shape: show the row counts and hyperparameter names of the real first fit and the expected value.  freeze: freeze once the visually checked number of hyperparameters is given.  complete: check everything.
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kit_common import *
def js(p):
    try: return json.load(open(p, encoding="utf-8"))
    except Exception: return None
def check_one(root, C, i, shape=True):   # returns the list of problems; empty means correct
    J = lambda *f: os.path.join(root, *f); d = J("results", i); MD = {x["id"]: x for x in rd(J(FROZEN[0]))}; m = MD[i]; w = {x["id"]: x for x in rd(J(FROZEN[1]))}[i]
    s = js(os.path.join(d, "status.json"))
    if s is None: return ["status.json is missing or unreadable"]
    e = [k + " differs" for k in ("role", "family", "formula") if s.get(k) != m[k]]
    if s.get("id") != i: e.append("id differs")
    if {k: str(v) for k, v in (s.get("sig") or {}).items()} != {k: w[k] for k in w if k != "id"}: e.append("input signature differs")
    if s.get("engine") != ("MOCK" if C["mock"] else "INLA"): e.append("engine differs")
    if s.get("threads") != "1:1": e.append("thread record is missing or differs")
    if s.get("safe_option") is not True: e.append("safe record is missing or off")
    if not s.get("mode_status"): e.append("mode record is missing")
    need = {"start.json", "inla_stdout.txt", "warnings.txt"}
    if s.get("status") == "OK": need |= {"model.rds", "fixed.csv", "fit.csv", "shape.json"} | ({"cpo.csv"} if m["cpo"] == "1" else set())
    out = s.get("outputs") or {}
    if set(out) != need or set(os.listdir(d)) != need | {"status.json"}: e.append("files missing or extra")
    for f in sorted(need):
        p = os.path.join(d, f)
        if not os.path.isfile(p) or sha(p) != out.get(f): e.append(f + " hash differs")
    p = os.path.join(d, "inla_stdout.txt")
    if os.path.isfile(p) and sum("inla.core.safe" in x for x in open(p, encoding="utf-8", errors="replace")) != s.get("safe_lines"): e.append("safe record count differs from stdout")
    if s.get("status") == "FAILED_ALLOWED":
        if m["role"] != LIK or not s.get("reason"): e.append("failure not allowed")
        return e
    if s.get("status") != "OK": return e + ["not successful: %s" % s.get("status")]
    if s.get("mode_status") != "0" or s.get("ok") is not True or s.get("received") != "match": e.append("problem with mode status, ok or received input")
    sh = js(os.path.join(d, "shape.json")) or {}; V = m["vars"].split(";")
    if sh.get("n_fitted") != int(w["n_rows"]) or sh.get("n_fixed") != len(V) + 1: e.append("fitted values or fixed-effect row count differs")
    if os.path.isfile(os.path.join(d, "fixed.csv")):
        F = rd(os.path.join(d, "fixed.csv"))
        if sorted(x["variable"] for x in F) != sorted(["(Intercept)"] + V) or not all(math.isfinite(float(x[k])) for x in F for k in ("mean", "sd", "lo", "hi")): e.append("fixed-effect list or values are not valid")
    if shape:
        z = js(J(SHAPE)); a = MD[C["main_id"]]
        if not z: return e + ["output shape is not frozen"]
        if i == C["main_id"] and (sha(os.path.join(d, "status.json")) != z["first_status_sha256"] or sh != z["shape"]): e.append("differs from the frozen first fit")
        if m["family"] == a["family"] and m["struct"] == a["struct"] and sh.get("hyper") != z["shape"]["hyper"]: e.append("hyperparameter names or count differ from the first fit")
    return e
def complete(root, C):
    J = lambda f: os.path.join(root, f); h0 = hash_check(root); ids = [m["id"] for m in rd(J(FROZEN[0]))]; bad, st = [], {}
    have = sorted(os.listdir(J("results"))) if os.path.isdir(J("results")) else []
    if set(have) - set(ids): bad.append("result not in the list: " + ",".join(sorted(set(have) - set(ids))))
    for i in ids:
        if i not in have: bad.append(i + ": no result"); continue
        bad += ["%s: %s" % (i, x) for x in check_one(root, C, i)]; s = js(J("results/%s/status.json" % i))
        if s: st[i] = dict(status=s.get("status"), reason=s.get("reason"), safe_lines=s.get("safe_lines"), sha256=sha(J("results/%s/status.json" % i)))
    log = "".join(open(J(f), encoding="utf-8").read() for f in ("records/log_first.txt", "records/log_all.txt") if os.path.isfile(J(f)))
    if sorted(re.findall(r"^\S+ \S+ model start (\S+)$", log, re.M)) != sorted(ids): bad.append("not exactly one run recorded per model")
    for k in ("first", "all"):
        p = J("records/lock_%s/exit_code" % k)
        if not os.path.isfile(p) or open(p).read().strip() != "0": bad.append(k + " run did not end normally")
    return bad, dict(pre_sha256=h0, shape_sha256=sha(J(SHAPE)) if os.path.isfile(J(SHAPE)) else None, n_models=len(ids), n_ok=sum(x["status"] == "OK" for x in st.values()),
                     allowed_failures={i: x["reason"] for i, x in st.items() if x["status"] == "FAILED_ALLOWED"}, safe={i: x["safe_lines"] for i, x in st.items() if x["safe_lines"]}, status=st)
def main():
    if len(sys.argv) < 3 or sys.argv[2] not in ("shape", "freeze", "complete"): die(93, "usage: kit_check.py <study folder> shape|freeze <n hyperparameters>|complete")
    root, what = os.path.abspath(sys.argv[1]), sys.argv[2]; C = config(root); J = lambda f: os.path.join(root, f); hash_check(root)
    if what == "complete":
        bad, z = complete(root, C)
        for b in bad: print("problem:", b)
        if bad: die(97, "completeness check failed: %d problem(s)" % len(bad))
        if os.path.exists(J(DONE)):
            if js(J(DONE)) != z: die(97, "differs from the earlier completion record")
        else:
            with open(J(DONE), "x", encoding="utf-8") as o: json.dump(z, o, ensure_ascii=False, indent=1)
        print("completeness check: total %d, ok %d, likelihood-comparison failures %d %s, safe records %s\ncompletion record SHA-256 %s" % (z["n_models"], z["n_ok"], len(z["allowed_failures"]), z["allowed_failures"], z["safe"], sha(J(DONE)))); return
    i = C["main_id"]; e = check_one(root, C, i, shape=False)
    if e: die(97, "first-fit check failed: " + "; ".join(e))
    sh = js(J("results/%s/shape.json" % i)); g = int(rd(J(FROZEN[0]))[0]["n_hyper_guess"])
    print("first fit %s: %d fitted rows, %d fixed-effect rows, %d hyperparameters %s, random-effect rows %s. Kit expects %d hyperparameters (%s)" % (i, sh["n_fitted"], sh["n_fixed"], sh["n_hyper"], sh["hyper"], sh["random"], g, "same" if g == sh["n_hyper"] else "different, find out why"))
    if what == "freeze":
        if len(sys.argv) != 4 or sys.argv[3] != str(sh["n_hyper"]): die(97, "the given hyperparameter count differs from the real first fit")
        if os.path.exists(J(SHAPE)): die(94, "already frozen")
        with open(J(SHAPE), "x", encoding="utf-8") as o: json.dump(dict(main_id=i, engine="MOCK" if C["mock"] else "INLA", n_hyper_guess=g, shape=sh, first_status_sha256=sha(J("results/%s/status.json" % i))), o, ensure_ascii=False, indent=1)
        print("output shape frozen, SHA-256 " + sha(J(SHAPE)))
if __name__ == "__main__": main()
