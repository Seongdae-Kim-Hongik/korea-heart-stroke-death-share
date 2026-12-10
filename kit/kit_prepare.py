# 적합 전 고정: python3 -I kit_prepare.py <호 폴더>   목록·서명·분모를 고정하고 해시 목록을 만든다. 적합하지 않는다.
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kit_common import *
root = os.path.abspath(sys.argv[1]); C = config(root); J = lambda f: os.path.join(root, f)
for f in FROZEN + [PRE, "결과", "기록"]:
    if os.path.exists(J(f)): die(94, "이미 고정했거나 실행함: " + f)
P = rd(J(C["panel"])); M = rd(J(C["models"])); A = {r["sigungu_cd"]: int(r["area"]) for r in rd(J(C["area_map"]))}
n, T, y0 = C["n_area"], C["n_time"], C["year_start"]
if len(A) != n or sorted(A.values()) != list(range(1, n + 1)): die(93, "지역 순서표가 1..n이 아님")
if any(A.get(r["sigungu_cd"]) != int(r["area"]) for r in P): die(93, "패널의 지역번호가 순서표와 다름")
cells = [(int(r["year"]), int(r["area"])) for r in P]
if len(set(cells)) != len(cells) or set(cells) != {(y, a) for y in range(y0, y0 + T) for a in range(1, n + 1)}: die(93, "패널이 지역×연도 전체 목록과 다름")
if not M or list(M[0]) != MCOL: die(93, "모형 목록의 열이 다름. 필요한 열: " + ",".join(MCOL))
ids = [m["id"] for m in M]
if len(set(ids)) != len(ids) or any(not re.fullmatch(r"[A-Za-z0-9_]+", i) for i in ids): die(93, "모형 이름이 겹치거나 영문·숫자·밑줄이 아님")
comp = {k: read_graph(J(p), n) for k, p in C["graphs"].items()}
main = [m for m in M if m["role"] == "주모형"]
if len(main) != 1 or main[0]["id"] != C["main_id"] or main[0]["group"]: die(93, "주모형은 하나이고 main_id와 같아야 하며 분모에 넣지 않음")
main = main[0]
if main["vars"].split(";") != C["hyp_vars"] + C["control_vars"]: die(93, "주모형 변수가 hyp_vars+control_vars와 다름")
if main["need_waic"] != "1" or main["cpo"] != "1" or main["rows"] != C["base_rows"]: die(93, "주모형은 WAIC와 CPO가 필요하고 기준 행을 써야 함")
base = {(r["year"], r["area"]) for r in P if r[C["base_rows"]] == "1"}
if len(base) != C["base_n_rows"]: die(93, "기준 행 수가 다름: %d" % len(base))
if len({a for _, a in base}) != n: die(93, "기준 행에 없는 지역이 있음")
FM, SG, seen = [], [], {}
for m in M:
    i = m["id"]; V = m["vars"].split(";")
    if m["role"] not in ROLES or m["family"] not in FAM or m["graph"] not in comp: die(93, i + ": 역할·우도·그래프가 목록에 없음")
    if m["cpo"] not in "01" or m["need_waic"] not in "01" or not m["timeout"].isdigit(): die(93, i + ": cpo·need_waic·timeout이 올바르지 않음")
    if len(set(V)) != len(V) or any(v not in P[0] for v in V + [m["y"], m["rows"]]): die(93, i + ": 변수가 겹치거나 패널에 없음")
    if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", v) for v in V + [m["y"]]): die(93, i + ": 변수 이름이 올바르지 않음")
    if set(V + [m["y"]]) & {"area", "time", "yiid", "id", "st", "EOFF", "NTR"}: die(93, i + ": 키트가 쓰는 이름")
    if any(r[m["rows"]] not in ("0", "1") for r in P): die(93, i + ": 행 표시가 0/1이 아님")
    if not {(r["year"], r["area"]) for r in P if r[m["rows"]] == "1"} <= base: die(93, i + ": 기준 행 밖의 행을 씀")
    if (m["role"] == LIK) and (m["group"] or m["need_waic"] != "1" or m["rows"] != main["rows"] or m["vars"] != main["vars"] or m["y"] != main["y"] or m["struct"] not in ("main", "typeI")):
        die(93, i + ": 비교용 우도는 주모형과 행·변수·결과가 같고 분모 밖이며 WAIC가 필요함")
    if m["struct"].startswith("KH") and m["rows"] != C["base_rows"]: die(93, i + ": KH는 기준 행만 씀")
    if (m["family"] in BIN) != bool(m["ntcol"] and m["offcol"] and not m["ecol"]) or (m["family"] not in BIN) != bool(m["ecol"] and not m["ntcol"] and not m["offcol"]): die(93, i + ": E 또는 Ntrials·offset 열을 잘못 적음")
    s, key = signature(m, P)
    if key in seen: die(93, "%s: %s와 사양이 같음" % (i, seen[key]))
    seen[key] = i; f, h = formula(m, T, n, comp[m["graph"]])
    FM.append(dict(m, formula=f, n_hyper_guess=h)); SG.append(s)
if M[0]["id"] != C["main_id"]: die(93, "주모형이 목록의 첫 줄이어야 함")
D = []; G = list(dict.fromkeys(m["group"] for m in M if m["group"]))
if set(G) != set(C["group_denominators"]): die(93, "묶음 이름이 설정의 분모와 다름: %s" % G)
for g in G:
    gm = [m for m in M if m["group"] == g]
    if any(m["role"] == LIK for m in gm) or len(gm) != C["group_denominators"][g]: die(93, "%s: 모형 수 %d가 설정의 분모와 다름" % (g, len(gm)))
    for v in C["hyp_vars"]: D.append(dict(group=g, variable=v, n_models=sum(v in m["vars"].split(";") for m in gm)))
for k in ("credible_same_min", "same_direction_min"):
    q = C["criteria"].get(k)
    if not (isinstance(q, list) and len(q) == 2 and all(type(x) is int for x in q) and 0 < q[0] <= q[1]): die(93, "판정 기준은 [정수, 정수]여야 함: " + k)
wr(J(FROZEN[0]), FM, MCOL + ["formula", "n_hyper_guess"]); wr(J(FROZEN[1]), SG, ["id", "n_rows", "rows_md5", "y_md5", "x_md5"]); wr(J(FROZEN[2]), D, ["group", "variable", "n_models"])
files = ["config.json", C["panel"], C["models"], C["area_map"]] + list(C["graphs"].values()) + C.get("extra_files", []) + FROZEN
ab = [os.path.join(KIT, f) for f in KITFILES + ([MOCKFILE] if C["mock"] else [])]
with open(J(PRE), "x", encoding="utf-8") as o:
    for f in files: o.write("%s  %s\n" % (sha(J(f)), f))
    for f in ab: o.write("%s  %s\n" % (sha(f), f))
print("고정: 모형 %d개(비교용 우도 %d개), 묶음 %s, 해시 %d개" % (len(M), sum(m["role"] == LIK for m in M), C["group_denominators"], len(files) + len(ab)))
print("적합 전 해시 목록 SHA-256 " + sha(J(PRE)))
