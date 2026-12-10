# Common run kit: read config and model list, build formulas, input signatures. Standard library only. Never alters or fills the data.
import csv, hashlib, json, math, os, re, sys
KIT = os.path.dirname(os.path.abspath(__file__))
KITFILES = ["kit_common.py", "kit_prepare.py", "kit_drive.py", "kit_check.py", "kit_summary.py", "kit_fit.R", "kit_kh.R", "graph_593.graph"]
MOCKFILE = os.path.join("tests", "mock_engine.R")
FROZEN = ["lists/frozen_models.csv", "lists/frozen_signatures.csv", "lists/frozen_denominators.csv"]
PRE = "00_SHA256_prefit.txt"; SHAPE = "lists/output_shape_frozen.json"; DONE = "records/done.json"; ALLOW = "lists/allow.txt"
LIK = "likelihood_comparison"; ROLES = ["main", "alternative", "sensitivity", "structure", "negative_control", LIK]
FAM = {"poisson": 0, "nbinomial": 1, "binomial": 0, "betabinomial": 1}   # number of hyperparameters of the likelihood (expected value; fixed after matching the first real fit)
BIN = ("binomial", "betabinomial")
MCOL = ["id", "batch", "group", "role", "family", "y", "ecol", "ntcol", "offcol", "vars", "struct", "graph", "rows", "cpo", "need_waic", "timeout", "note"]
def die(code, msg): print("[kit] stopped: " + msg, flush=True); sys.exit(code)
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def md5(lines): return hashlib.md5("\n".join(lines).encode("utf-8")).hexdigest()
def rd(p):
    with open(p, encoding="utf-8-sig", newline="") as f: return list(csv.DictReader(f))
def wr(p, rows, cols):
    if os.path.exists(p): die(94, "already exists: " + p)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
def config(root):
    c = json.load(open(os.path.join(root, "config.json"), encoding="utf-8"))
    need = ["ho", "mock", "panel", "models", "area_map", "graphs", "n_area", "year_start", "n_time", "base_rows", "base_n_rows", "main_id", "hyp_vars", "control_vars", "group_denominators", "criteria"]
    miss = [k for k in need if k not in c]
    if miss: die(93, "missing from config: " + ",".join(miss))
    if not isinstance(c["mock"], bool): die(93, "mock must be true or false")
    real = os.path.realpath(root)
    if c["mock"] != ("/kit_mock_" in real): die(93, "mock runs only inside a kit_mock_ folder and real runs only outside one")
    if any(k.startswith("KIT_") for k in os.environ): die(93, "a KIT_ environment variable is set")
    return c
def struct(m, T, n, ncomp):
    area = lambda h: "f(area,model='bym2',graph=g,scale.model=TRUE,constr=TRUE,hyper=%s)" % h
    tm = "f(time,model='rw1',values=1:%d,scale.model=TRUE,hyper=pcp)" % T; yi = "f(yiid,model='iid',values=1:%d,hyper=pcp)" % T
    rank = {"KH2": n, "KH3": ncomp * T, "KH4": n + ncomp * (T - 1)}
    S = {"main": ([area("pc"), tm, yi], 4), "typeI": ([area("pc"), tm, yi, "f(id,model='iid',hyper=pcp)"], 5),
         "icar": (["f(area,model='besag',graph=g,scale.model=TRUE,constr=TRUE,hyper=pcp)", tm, yi], 3),
         "iid": (["f(area,model='iid',hyper=pcp)", tm, yi], 3), "nospatial": ([tm, yi], 2),
         "pcA": ([area("pcA"), tm, yi], 4), "pcB": ([area("pcB"), tm, yi], 4), "pcC": ([area("pcC"), tm, yi], 4),
         "rw2": ([area("pc"), tm.replace("rw1", "rw2"), yi], 4),
         "ar1": ([area("pc"), "f(time,model='ar1',values=1:%d,hyper=list(prec=list(prior='pc.prec',param=c(0.5,0.01))))" % T, yi], 5),
         "sidoyear": (["f(sido_year,model='iid',hyper=pcp)", area("pc"), tm, yi], 5)}
    for k, r in rank.items():
        S[k] = (["f(st,model='generic0',Cmatrix=KHQ,rankdef=%d,constr=FALSE,extraconstr=KHC,hyper=pcp,values=1:%d)" % (r, n * T), area("pc"), tm, yi], 5)
    if m["struct"] not in S: die(93, "%s: unknown structure %s" % (m["id"], m["struct"]))
    return S[m["struct"]]
def formula(m, T, n, ncomp):
    s, h = struct(m, T, n, ncomp)
    off = ["offset(%s)" % m["offcol"]] if m["family"] in BIN else []
    return "%s~1+%s" % (m["y"], "+".join(m["vars"].split(";") + s + off)), h + FAM[m["family"]]
def read_graph(p, n):
    t = [int(x) for x in open(p).read().split()]
    if t[0] != n: die(93, "graph area count differs: " + p)
    i = 1; nb = {}
    for _ in range(n): a, k = t[i], t[i + 1]; nb[a] = t[i + 2:i + 2 + k]; i += 2 + k
    if i != len(t) or sorted(nb) != list(range(1, n + 1)) or any(a not in nb[b] for a in nb for b in nb[a]): die(93, "graph is not valid: " + p)
    seen, comp = set(), 0
    for a in nb:
        if a in seen: continue
        comp += 1; todo = [a]; seen.add(a)
        while todo:
            for b in nb[todo.pop()]:
                if b not in seen: seen.add(b); todo.append(b)
    return comp
def num(r, k, who):
    try: v = float(r[k])
    except (KeyError, ValueError): die(93, "%s: %s is missing or not a number (%s %s)" % (who, k, r.get("year"), r.get("area")))
    if not math.isfinite(v): die(93, "%s: %s is not finite" % (who, k))
    return v
def signature(m, P):   # same signature as R (sig_make in kit_fit.R), built independently
    i = m["id"]; R = sorted((r for r in P if r[m["rows"]] == "1"), key=lambda r: (int(r["year"]), int(r["area"])))
    k = ["%d,%d" % (int(r["year"]), int(r["area"])) for r in R]
    if not R or len(set(k)) != len(k): die(93, i + ": no rows, or duplicated area-year")
    yl = []
    for r, q in zip(R, k):
        y = num(r, m["y"], i)
        if y != round(y) or y < 0: die(93, i + ": outcome is not a non-negative integer")
        if m["family"] in BIN:
            N = num(r, m["ntcol"], i)
            if N != round(N) or N <= 0 or y > N: die(93, i + ": Ntrials is not valid")
            t = "NA,%.0f,%.9e" % (N, num(r, m["offcol"], i))
        else:
            e = num(r, m["ecol"], i)
            if e <= 0: die(93, i + ": E is zero or negative")
            t = "%.9e,NA,NA" % e
        yl.append("%s,%.0f,%s" % (q, y, t))
    V = m["vars"].split(";"); col = {v: ["%.8f" % num(r, v, i) for r in R] for v in V}
    xl = [",".join(V)] + [",".join(z) for z in zip(*[col[v] for v in V])]
    if m["struct"] == "sidoyear": xl += ["%d" % int(r["sido_year"]) for r in R]
    s = dict(id=i, n_rows=len(R), rows_md5=md5(k), y_md5=md5(yl), x_md5=md5(xl))
    key = (m["family"], m["struct"], m["graph"], s["rows_md5"], s["y_md5"], tuple(sorted(md5(c) for c in col.values())))
    return s, key
def hash_check(root):   # re-check the whole pre-fit list; return the hash of the list file
    p = os.path.join(root, PRE)
    if not os.path.isfile(p): die(95, "pre-fit hash list is missing")
    for ln in open(p, encoding="utf-8"):
        h, f = ln.rstrip("\n").split("  ", 1); q = f if os.path.isabs(f) else os.path.join(root, f)
        if not os.path.isfile(q) or sha(q) != h: die(95, "hash differs: " + f)
    return sha(p)
def allowed(root, what, *hs):   # line written by the coordinator: first|all|summary and hashes
    p = os.path.join(root, ALLOW); want = " ".join((what,) + hs)
    if not os.path.isfile(p) or want not in [x.strip() for x in open(p, encoding="utf-8")]: die(98, "no permission record: " + want)
def judge(k, n, crit):   # compare k/n >= a/b with integers
    a, b = crit
    if not all(type(x) is int for x in (k, n, a, b)) or n <= 0 or b <= 0 or not 0 <= k <= n: die(97, "decision counts are not valid")
    return k * b >= a * n
def credible(lo, hi): return lo > 0 or hi < 0   # unrounded log-scale interval; touching 0 is not credible
