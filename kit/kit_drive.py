# 실행기: python3 -I kit_drive.py <호 폴더> first|all   한 번만 실행된다(잠금 폴더를 지우지 않음). 모형마다 R을 하나씩 차례로 띄운다.
#  종료 코드: 0 정상, 90 이미 실행함, 91 입력·기록 문제, 92 모형 실패, 93 설정, 94 결과 폴더, 95 해시, 96 R 수·부하·디스크, 97 확인 실패, 98 허용 없음, 99 R이 비정상 종료
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import secrets, shutil, subprocess, time
from kit_common import *
import kit_check
if len(sys.argv) != 3 or sys.argv[2] not in ("first", "all"): die(93, "사용법: kit_drive.py <호 폴더> first|all")
root, what = os.path.abspath(sys.argv[1]), sys.argv[2]; C = config(root); J = lambda f: os.path.join(root, f)
h0 = hash_check(root); M = rd(J(FROZEN[0])); role = {m["id"]: m["role"] for m in M}; first = C["main_id"]
if not C["mock"]: allowed(root, *(("first", h0) if what == "first" else ("all", h0, sha(J(SHAPE)) if os.path.exists(J(SHAPE)) else "없음")))
os.makedirs(J("기록"), exist_ok=True); K = J("기록/잠금_" + what)
try: os.mkdir(K)
except FileExistsError: die(90, "이미 실행 중이거나 실행한 적이 있음: " + K)
token = secrets.token_hex(16)
with open(os.path.join(K, "실행표"), "w") as o: o.write(token + "\n")
LOG = J("기록/log_%s.txt" % what)
def say(s):
    s = time.strftime("%F %T ") + s; print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as o: o.write(s + "\n")
def end(code, why):
    say("종료 코드 %d (%s)" % (code, why))
    with open(os.path.join(K, "종료코드"), "w") as o: o.write("%d\n" % code)
    sys.exit(code)
def status():
    a = subprocess.run(["ps", "axo", "comm="], capture_output=True, text=True); b = subprocess.run(["ps", "axo", "command="], capture_output=True, text=True)
    if a.returncode or b.returncode or not a.stdout.strip(): end(96, "R 수를 확인하지 못함")
    nr = sum(bool(re.search(r"(^|/)(R|Rscript)$", x.strip())) for x in a.stdout.splitlines())
    ho = "/sk_work/%s/" % C["ho"]; mine = sum(bool(re.match(r"\S*/?(R|Rscript) ", x)) and ho in x for x in b.stdout.splitlines())
    return nr, mine, os.getloadavg()[0], min(shutil.disk_usage(p).free for p in (root, os.environ.get("TMPDIR", "/tmp"))) / 1e9
def gate(i):
    if C["mock"]: return
    for k in range(361):
        nr, mine, ld, gb = status()
        if mine: end(96, "이 호의 다른 R이 실행 중")
        if gb < 12: end(96, "남은 디스크 %.1fGB" % gb)
        if nr + 1 < 7 and ld < 14: return   # 59번 규칙: 이 R을 더해 전체 R 7개 미만, 1분 부하 14 미만. 모형마다 확인
        if k == 0: say("기다림 %s: R %d개, 부하 %.1f" % (i, nr, ld))
        if k < 360: time.sleep(60)
    end(96, "6시간 동안 R 수나 부하가 기준을 넘음")
try:
    have = sorted(os.listdir(J("결과"))) if os.path.isdir(J("결과")) else []
    if what == "first":
        if have: end(94, "결과 폴더가 비어 있지 않음")
        todo = [first]
    else:
        if have != [first]: end(94, "결과 폴더에 첫 적합 하나만 있어야 함")
        if not os.path.isfile(J(SHAPE)): end(97, "출력 구조를 아직 고정하지 않음")
        e = kit_check.check_one(root, C, first)
        if e: end(97, "첫 적합 확인 실패: " + "; ".join(e))
        todo = [m["id"] for m in M if m["id"] != first]
    say("시작 %s: 모형 %d개, 적합 전 해시 %s%s" % (what, len(todo), h0, ", 가짜 엔진" if C["mock"] else ""))
    if not C["mock"]: subprocess.Popen(["/usr/bin/caffeinate", "-i", "-w", str(os.getpid())])
    for i in todo:
        gate(i)
        if hash_check(root) != h0: end(95, "해시 목록이 바뀜")
        say("모형 시작 " + i)
        with open(LOG, "a", encoding="utf-8") as o:
            rc = subprocess.run(["Rscript", "--vanilla", os.path.join(KIT, "kit_fit.R"), root, i, token], stdin=subprocess.DEVNULL, stdout=o, stderr=subprocess.STDOUT, cwd=root).returncode
        if rc not in (0, 20, 91, 92): end(99, "R이 비정상 종료(%d): %s" % (rc, i))
        if rc in (91, 92): end(rc, "멈춤: " + i)
        if rc == 20 and role[i] != LIK: end(92, "허용되지 않은 실패: " + i)
        e = kit_check.check_one(root, C, i, shape=what == "all")
        if e: end(97, "%s 확인 실패: %s" % (i, "; ".join(e)))
        say("모형 끝 %s: %s" % (i, "성공" if rc == 0 else "비교용 우도 실패(기록하고 계속)"))
    if hash_check(root) != h0: end(95, "해시 목록이 바뀜")
except SystemExit as x:
    if not os.path.exists(os.path.join(K, "종료코드")): end(x.code if isinstance(x.code, int) else 1, "검사에서 멈춤")
    raise
except BaseException as x: end(130, "멈춤: %s" % type(x).__name__)
end(0, "끝. 다음은 " + ("출력 구조 확인" if what == "first" else "완료 확인"))
