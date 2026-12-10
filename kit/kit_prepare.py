# Pre-fit freeze: python3 -I kit_prepare.py <study folder>   freezes the model list, signatures and denominators and writes the hash list. Fits nothing.
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kit_common import *
root = os.path.abspath(sys.argv[1]); C = config(root); J = lambda f: os.path.join(root, f)
for f in FROZEN + [PRE, "results", "records"]:
    if os.path.exists(J(f)): die(94, "already frozen or run: " + f)
P = rd(J(C["panel"])); M = rd(J(C["models"])); A = {r["sigungu_cd"]: int(r["area"]) for r in rd(J(C["area_map"]))}
n, T, y0 = C["n_area"], C["n_time"], C["year_start"]
if len(A) != n or sorted(A.values()) != list(range(1, n + 1)): die(93, "area order table is not 1..n")
if any(A.get(r["sigungu_cd"]) != int(r["area"]) for r in P): die(93, "area number in the panel differs from the order table")
cells = [(int(r["year"]), int(r["area"])) for r in P]
if len(set(cells)) != len(cells) or set(cells) != {(y, a) for y in range(y0, y0 + T) for a in range(1, n + 1)}: die(93, "panel differs from the full area x year list")
if not M or list(M[0]) != MCOL: die(93, "model list columns differ. Required columns: " + ",".join(MCOL))
ids = [m["id"] for m in M]
if len(set(ids)) != len(ids) or any(not re.fullmatch(r"[A-Za-z0-9_]+", i) for i in ids): die(93, "model ids are duplicated or not letters, digits and underscores")
comp = {k: read_graph(J(p), n) for k, p in C["graphs"].items()}
main = [m for m in M if m["role"] == "main"]
if len(main) != 1 or main[0]["id"] != C["main_id"] or main[0]["group"]: die(93, "there must be exactly one main model, equal to main_id and outside the denominators")
main = main[0]
if main["vars"].split(";") != C["hyp_vars"] + C["control_vars"]: die(93, "main model variables differ from hyp_vars+control_vars")
if main["need_waic"] != "1" or main["cpo"] != "1" or main["rows"] != C["base_rows"]: die(93, "main model needs WAIC and CPO and must use the base rows")
base = {(r["year"], r["area"]) for r in P if r[C["base_rows"]] == "1"}
if len(base) != C["base_n_rows"]: die(93, "base row count differs: %d" % len(base))
if len({a for _, a in base}) != n: die(93, "an area is missing from the base rows")
FM, SG, seen = [], [], {}
for m in M:
    i = m["id"]; V = m["vars"].split(";")
    if m["role"] not in ROLES or m["family"] not in FAM or m["graph"] not in comp: die(93, i + ": role, likelihood or graph is not in the list")
    if m["cpo"] not in "01" or m["need_waic"] not in "01" or not m["timeout"].isdigit(): die(93, i + ": cpo, need_waic or timeout is not valid")
    if len(set(V)) != len(V) or any(v not in P[0] for v in V + [m["y"], m["rows"]]): die(93, i + ": variables are duplicated or not in the panel")
    if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", v) for v in V + [m["y"]]): die(93, i + ": variable name is not valid")
    if set(V + [m["y"]]) & {"area", "time", "yiid", "id", "st", "EOFF", "NTR"}: die(93, i + ": name reserved by the kit")
    if any(r[m["rows"]] not in ("0", "1") for r in P): die(93, i + ": row flag is not 0/1")
    if not {(r["year"], r["area"]) for r in P if r[m["rows"]] == "1"} <= base: die(93, i + ": uses rows outside the base rows")
    if (m["role"] == LIK) and (m["group"] or m["need_waic"] != "1" or m["rows"] != main["rows"] or m["vars"] != main["vars"] or m["y"] != main["y"] or m["struct"] not in ("main", "typeI")):
        die(93, i + ": a likelihood-comparison model must match the main model in rows, variables and outcome, stay outside the denominators and need WAIC")
    if m["struct"].startswith("KH") and m["rows"] != C["base_rows"]: die(93, i + ": KH uses the base rows only")
    if (m["family"] in BIN) != bool(m["ntcol"] and m["offcol"] and not m["ecol"]) or (m["family"] not in BIN) != bool(m["ecol"] and not m["ntcol"] and not m["offcol"]): die(93, i + ": E or Ntrials/offset columns are wrongly specified")
    s, key = signature(m, P)
    if key in seen: die(93, "%s: same specification as %s" % (i, seen[key]))
    seen[key] = i; f, h = formula(m, T, n, comp[m["graph"]])
    FM.append(dict(m, formula=f, n_hyper_guess=h)); SG.append(s)
if M[0]["id"] != C["main_id"]: die(93, "the main model must be the first line of the list")
D = []; G = list(dict.fromkeys(m["group"] for m in M if m["group"]))
if set(G) != set(C["group_denominators"]): die(93, "group names differ from the denominators in config: %s" % G)
for g in G:
    gm = [m for m in M if m["group"] == g]
    if any(m["role"] == LIK for m in gm) or len(gm) != C["group_denominators"][g]: die(93, "%s: model count %d differs from the denominator in config" % (g, len(gm)))
    for v in C["hyp_vars"]: D.append(dict(group=g, variable=v, n_models=sum(v in m["vars"].split(";") for m in gm)))
for k in ("credible_same_min", "same_direction_min"):
    q = C["criteria"].get(k)
    if not (isinstance(q, list) and len(q) == 2 and all(type(x) is int for x in q) and 0 < q[0] <= q[1]): die(93, "decision criterion must be [integer, integer]: " + k)
wr(J(FROZEN[0]), FM, MCOL + ["formula", "n_hyper_guess"]); wr(J(FROZEN[1]), SG, ["id", "n_rows", "rows_md5", "y_md5", "x_md5"]); wr(J(FROZEN[2]), D, ["group", "variable", "n_models"])
files = ["config.json", C["panel"], C["models"], C["area_map"]] + list(C["graphs"].values()) + C.get("extra_files", []) + FROZEN
ab = [os.path.join(KIT, f) for f in KITFILES + ([MOCKFILE] if C["mock"] else [])]
with open(J(PRE), "x", encoding="utf-8") as o:
    for f in files: o.write("%s  %s\n" % (sha(J(f)), f))
    for f in ab: o.write("%s  %s\n" % (sha(f), f))
print("frozen: %d models (%d likelihood-comparison), groups %s, %d hashes" % (len(M), sum(m["role"] == LIK for m in M), C["group_denominators"], len(files) + len(ab)))
print("pre-fit hash list SHA-256 " + sha(J(PRE)))
