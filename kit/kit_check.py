# 확인: python3 -I kit_check.py <호 폴더> shape|freeze <초모수 수>|complete   계수·WAIC는 출력하지 않는다(고정효과는 유한한지만 확인).
#  shape: 실제 첫 적합의 행 수·초모수 이름과 예상값을 보여 준다.  freeze: 눈으로 확인한 초모수 수를 적으면 고정한다.  complete: 전체를 확인한다.
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kit_common import *
def js(p):
    try: return json.load(open(p, encoding="utf-8"))
    except Exception: return None
def check_one(root, C, i, shape=True):   # 문제 목록을 돌려준다. 비어 있으면 맞음
    J = lambda *f: os.path.join(root, *f); d = J("결과", i); MD = {x["id"]: x for x in rd(J(FROZEN[0]))}; m = MD[i]; w = {x["id"]: x for x in rd(J(FROZEN[1]))}[i]
    s = js(os.path.join(d, "status.json"))
    if s is None: return ["status.json이 없거나 읽지 못함"]
    e = [k + " 다름" for k in ("role", "family", "formula") if s.get(k) != m[k]]
    if s.get("id") != i: e.append("id 다름")
    if {k: str(v) for k, v in (s.get("sig") or {}).items()} != {k: w[k] for k in w if k != "id"}: e.append("입력 서명 다름")
    if s.get("engine") != ("MOCK" if C["mock"] else "INLA"): e.append("엔진 다름")
    if s.get("threads") != "1:1": e.append("스레드 기록이 없거나 다름")
    if s.get("safe_option") is not True: e.append("safe 기록이 없거나 꺼짐")
    if not s.get("mode_status"): e.append("모드 기록 없음")
    need = {"시작.json", "inla_stdout.txt", "warnings.txt"}
    if s.get("status") == "OK": need |= {"model.rds", "fixed.csv", "fit.csv", "shape.json"} | ({"cpo.csv"} if m["cpo"] == "1" else set())
    out = s.get("outputs") or {}
    if set(out) != need or set(os.listdir(d)) != need | {"status.json"}: e.append("파일이 빠졌거나 더 있음")
    for f in sorted(need):
        p = os.path.join(d, f)
        if not os.path.isfile(p) or sha(p) != out.get(f): e.append(f + " 해시 다름")
    p = os.path.join(d, "inla_stdout.txt")
    if os.path.isfile(p) and sum("inla.core.safe" in x for x in open(p, encoding="utf-8", errors="replace")) != s.get("safe_lines"): e.append("safe 기록 수가 표준출력과 다름")
    if s.get("status") == "FAILED_ALLOWED":
        if m["role"] != LIK or not s.get("reason"): e.append("허용되지 않은 실패")
        return e
    if s.get("status") != "OK": return e + ["성공이 아님: %s" % s.get("status")]
    if s.get("mode_status") != "0" or s.get("ok") is not True or s.get("received") != "일치": e.append("모드 상태·ok·받은 입력 문제")
    sh = js(os.path.join(d, "shape.json")) or {}; V = m["vars"].split(";")
    if sh.get("n_fitted") != int(w["n_rows"]) or sh.get("n_fixed") != len(V) + 1: e.append("적합값이나 고정효과 행 수가 다름")
    if os.path.isfile(os.path.join(d, "fixed.csv")):
        F = rd(os.path.join(d, "fixed.csv"))
        if sorted(x["variable"] for x in F) != sorted(["(Intercept)"] + V) or not all(math.isfinite(float(x[k])) for x in F for k in ("mean", "sd", "lo", "hi")): e.append("고정효과 목록이나 값이 올바르지 않음")
    if shape:
        z = js(J(SHAPE)); a = MD[C["main_id"]]
        if not z: return e + ["출력 구조를 고정하지 않음"]
        if i == C["main_id"] and (sha(os.path.join(d, "status.json")) != z["first_status_sha256"] or sh != z["shape"]): e.append("고정한 첫 적합과 다름")
        if m["family"] == a["family"] and m["struct"] == a["struct"] and sh.get("hyper") != z["shape"]["hyper"]: e.append("초모수 이름이나 수가 첫 적합과 다름")
    return e
def complete(root, C):
    J = lambda f: os.path.join(root, f); h0 = hash_check(root); ids = [m["id"] for m in rd(J(FROZEN[0]))]; bad, st = [], {}
    have = sorted(os.listdir(J("결과"))) if os.path.isdir(J("결과")) else []
    if set(have) - set(ids): bad.append("목록에 없는 결과: " + ",".join(sorted(set(have) - set(ids))))
    for i in ids:
        if i not in have: bad.append(i + ": 결과 없음"); continue
        bad += ["%s: %s" % (i, x) for x in check_one(root, C, i)]; s = js(J("결과/%s/status.json" % i))
        if s: st[i] = dict(status=s.get("status"), reason=s.get("reason"), safe_lines=s.get("safe_lines"), sha256=sha(J("결과/%s/status.json" % i)))
    log = "".join(open(J(f), encoding="utf-8").read() for f in ("기록/log_first.txt", "기록/log_all.txt") if os.path.isfile(J(f)))
    if sorted(re.findall(r"^\S+ \S+ 모형 시작 (\S+)$", log, re.M)) != sorted(ids): bad.append("모형마다 정확히 한 번 실행한 기록이 아님")
    for k in ("first", "all"):
        p = J("기록/잠금_%s/종료코드" % k)
        if not os.path.isfile(p) or open(p).read().strip() != "0": bad.append(k + " 실행이 정상으로 끝나지 않음")
    return bad, dict(pre_sha256=h0, shape_sha256=sha(J(SHAPE)) if os.path.isfile(J(SHAPE)) else None, n_models=len(ids), n_ok=sum(x["status"] == "OK" for x in st.values()),
                     allowed_failures={i: x["reason"] for i, x in st.items() if x["status"] == "FAILED_ALLOWED"}, safe={i: x["safe_lines"] for i, x in st.items() if x["safe_lines"]}, status=st)
def main():
    if len(sys.argv) < 3 or sys.argv[2] not in ("shape", "freeze", "complete"): die(93, "사용법: kit_check.py <호 폴더> shape|freeze <초모수 수>|complete")
    root, what = os.path.abspath(sys.argv[1]), sys.argv[2]; C = config(root); J = lambda f: os.path.join(root, f); hash_check(root)
    if what == "complete":
        bad, z = complete(root, C)
        for b in bad: print("문제:", b)
        if bad: die(97, "완료 확인 실패 %d건" % len(bad))
        if os.path.exists(J(DONE)):
            if js(J(DONE)) != z: die(97, "이전 완료 기록과 다름")
        else:
            with open(J(DONE), "x", encoding="utf-8") as o: json.dump(z, o, ensure_ascii=False, indent=1)
        print("완료 확인: 전체 %d, 성공 %d, 비교용 우도 실패 %d %s, safe 기록 %s\n완료 기록 SHA-256 %s" % (z["n_models"], z["n_ok"], len(z["allowed_failures"]), z["allowed_failures"], z["safe"], sha(J(DONE)))); return
    i = C["main_id"]; e = check_one(root, C, i, shape=False)
    if e: die(97, "첫 적합 확인 실패: " + "; ".join(e))
    sh = js(J("결과/%s/shape.json" % i)); g = int(rd(J(FROZEN[0]))[0]["n_hyper_guess"])
    print("첫 적합 %s: 적합값 %d행, 고정효과 %d행, 초모수 %d개 %s, 무작위효과 행 %s. 키트 예상 초모수 %d개(%s)" % (i, sh["n_fitted"], sh["n_fixed"], sh["n_hyper"], sh["hyper"], sh["random"], g, "같음" if g == sh["n_hyper"] else "다름, 이유를 확인할 것"))
    if what == "freeze":
        if len(sys.argv) != 4 or sys.argv[3] != str(sh["n_hyper"]): die(97, "적은 초모수 수가 실제 첫 적합과 다름")
        if os.path.exists(J(SHAPE)): die(94, "이미 고정함")
        with open(J(SHAPE), "x", encoding="utf-8") as o: json.dump(dict(main_id=i, engine="MOCK" if C["mock"] else "INLA", n_hyper_guess=g, shape=sh, first_status_sha256=sha(J("결과/%s/status.json" % i))), o, ensure_ascii=False, indent=1)
        print("출력 구조 고정 SHA-256 " + sha(J(SHAPE)))
if __name__ == "__main__": main()
