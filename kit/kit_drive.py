# Runner: python3 -I kit_drive.py <study folder> first|all   runs only once (the lock folder is never deleted). Starts one R process per model, in turn.
#  Exit codes: 0 ok, 90 already run, 91 input or record problem, 92 model failed, 93 config, 94 results folder, 95 hash, 96 R count / load / disk, 97 check failed, 98 no permission, 99 R ended abnormally
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import secrets, shutil, subprocess, time
from kit_common import *
import kit_check
if len(sys.argv) != 3 or sys.argv[2] not in ("first", "all"): die(93, "usage: kit_drive.py <study folder> first|all")
root, what = os.path.abspath(sys.argv[1]), sys.argv[2]; C = config(root); J = lambda f: os.path.join(root, f)
h0 = hash_check(root); M = rd(J(FROZEN[0])); role = {m["id"]: m["role"] for m in M}; first = C["main_id"]
if not C["mock"]: allowed(root, *(("first", h0) if what == "first" else ("all", h0, sha(J(SHAPE)) if os.path.exists(J(SHAPE)) else "none")))
os.makedirs(J("records"), exist_ok=True); K = J("records/lock_" + what)
try: os.mkdir(K)
except FileExistsError: die(90, "already running or already run: " + K)
token = secrets.token_hex(16)
with open(os.path.join(K, "run_token"), "w") as o: o.write(token + "\n")
LOG = J("records/log_%s.txt" % what)
def say(s):
    s = time.strftime("%F %T ") + s; print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as o: o.write(s + "\n")
def end(code, why):
    say("exit code %d (%s)" % (code, why))
    with open(os.path.join(K, "exit_code"), "w") as o: o.write("%d\n" % code)
    sys.exit(code)
def status():
    a = subprocess.run(["ps", "axo", "comm="], capture_output=True, text=True); b = subprocess.run(["ps", "axo", "command="], capture_output=True, text=True)
    if a.returncode or b.returncode or not a.stdout.strip(): end(96, "could not count R processes")
    nr = sum(bool(re.search(r"(^|/)(R|Rscript)$", x.strip())) for x in a.stdout.splitlines())
    ho = "/sk_work/%s/" % C["ho"]; mine = sum(bool(re.match(r"\S*/?(R|Rscript) ", x)) and ho in x for x in b.stdout.splitlines())
    return nr, mine, os.getloadavg()[0], min(shutil.disk_usage(p).free for p in (root, os.environ.get("TMPDIR", "/tmp"))) / 1e9
def gate(i):
    if C["mock"]: return
    for k in range(361):
        nr, mine, ld, gb = status()
        if mine: end(96, "another R of this study is running")
        if gb < 12: end(96, "free disk %.1fGB" % gb)
        if nr + 1 < 7 and ld < 14: return   # resource rule: fewer than 7 R processes in total including this one, 1-min load below 14; checked for every model
        if k == 0: say("waiting %s: %d R processes, load %.1f" % (i, nr, ld))
        if k < 360: time.sleep(60)
    end(96, "R count or load stayed above the limit for 6 hours")
try:
    have = sorted(os.listdir(J("results"))) if os.path.isdir(J("results")) else []
    if what == "first":
        if have: end(94, "results folder is not empty")
        todo = [first]
    else:
        if have != [first]: end(94, "results folder must hold only the first fit")
        if not os.path.isfile(J(SHAPE)): end(97, "output shape is not frozen yet")
        e = kit_check.check_one(root, C, first)
        if e: end(97, "first-fit check failed: " + "; ".join(e))
        todo = [m["id"] for m in M if m["id"] != first]
    say("start %s: %d models, pre-fit hash %s%s" % (what, len(todo), h0, ", mock engine" if C["mock"] else ""))
    if not C["mock"]: subprocess.Popen(["/usr/bin/caffeinate", "-i", "-w", str(os.getpid())])
    for i in todo:
        gate(i)
        if hash_check(root) != h0: end(95, "hash list changed")
        say("model start " + i)
        with open(LOG, "a", encoding="utf-8") as o:
            rc = subprocess.run(["Rscript", "--vanilla", os.path.join(KIT, "kit_fit.R"), root, i, token], stdin=subprocess.DEVNULL, stdout=o, stderr=subprocess.STDOUT, cwd=root).returncode
        if rc not in (0, 20, 91, 92): end(99, "R ended abnormally (%d): %s" % (rc, i))
        if rc in (91, 92): end(rc, "stopped: " + i)
        if rc == 20 and role[i] != LIK: end(92, "failure not allowed: " + i)
        e = kit_check.check_one(root, C, i, shape=what == "all")
        if e: end(97, "%s check failed: %s" % (i, "; ".join(e)))
        say("model end %s: %s" % (i, "success" if rc == 0 else "likelihood-comparison failure (recorded, continuing)"))
    if hash_check(root) != h0: end(95, "hash list changed")
except SystemExit as x:
    if not os.path.exists(os.path.join(K, "exit_code")): end(x.code if isinstance(x.code, int) else 1, "stopped by a check")
    raise
except BaseException as x: end(130, "stopped: %s" % type(x).__name__)
end(0, "done. Next: " + ("check output shape" if what == "first" else "completeness check"))
