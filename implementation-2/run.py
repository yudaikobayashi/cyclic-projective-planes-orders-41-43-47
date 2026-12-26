# impl2 driver: runs pdx.exe chunk by chunk (resumable).  Usage:
#   python run.py <n> <case> <workers> [chunk]      case = A1 | A2 | B | A7c (n=53, see LOG)
# Each finished chunk leaves run/<n>_<case>/c<lo>_<hi>.txt (written atomically, last line DONE ...).
import sys, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
# optional env: IMPL2_EXE (default pdx.exe), IMPL2_RUN (default run), IMPL2_CQB3 (pre-kill budget, default = program default 300),
#               IMPL2_GWM (per-level weights, pdx_b.exe only)
# A file named STOP in this folder makes the driver stop launching new chunks (running chunks finish).
EXE = os.path.join(HERE, os.environ.get("IMPL2_EXE", "pdx.exe"))
RUN = os.environ.get("IMPL2_RUN", "run")
IDLE = 0x00000040

def case_args(n, case):
    v = n * n + n + 1
    env = {"GW": "1000"}
    if os.environ.get("IMPL2_CQB3"): env["CQB3"] = os.environ["IMPL2_CQB3"]
    if os.environ.get("IMPL2_GWM"): env["GWM"] = os.environ["IMPL2_GWM"]
    if case == "A1": return [v, n, "A", 1, 0, 0, 0], env
    if case == "A2": return [v, n, "A", 2, 0, 1, 0], env
    if case == "B":  return [v, n, "B", 0, 0, 0, 0], env
    raise SystemExit("unknown case")

def main():
    n = int(sys.argv[1]); case = sys.argv[2]; workers = int(sys.argv[3])
    cs = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    args, env = case_args(n, case)
    e = dict(os.environ); e.update(env)
    base = [EXE] + [str(a) for a in args]
    out = subprocess.run(base + ["0", "-2"], capture_output=True, text=True, env=e, creationflags=IDLE).stdout
    nopt = int(out.split("ROOTOPT=")[1].split()[0])
    d = os.path.join(HERE, RUN, f"{n}_{case}"); os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "info.txt"), "w").write(out + f"chunk={cs}\nargs={args}\nenv={env}\nexe={os.path.basename(EXE)}\n")
    chunks = [(lo, min(lo + cs, nopt)) for lo in range(0, nopt, cs)]
    if nopt == 0: chunks = [(0, 0)]
    todo = [c for c in chunks if not os.path.exists(os.path.join(d, f"c{c[0]}_{c[1]}.txt"))]
    print(f"{n} {case}: root options {nopt}, chunks {len(chunks)}, to do {len(todo)}", flush=True)
    def work(c):
        f = os.path.join(d, f"c{c[0]}_{c[1]}.txt")
        if os.path.exists(os.path.join(HERE, "STOP")): return False
        r = subprocess.run(base + [str(c[0]), str(c[1])], capture_output=True, text=True, env=e, creationflags=IDLE)
        lines = r.stdout.strip().splitlines()
        if r.returncode != 0 or not lines or not lines[-1].startswith("DONE"):
            open(f + ".err", "w").write(r.stdout + "\n" + r.stderr); return False
        open(f + ".tmp", "w").write(r.stdout); os.replace(f + ".tmp", f); return True
    t0 = time.time(); done = 0; bad = 0
    with ThreadPoolExecutor(workers) as ex:
        for ok in ex.map(work, todo):
            done += 1; bad += (not ok)
            if done % 50 == 0 or done == len(todo):
                open(os.path.join(d, "progress.txt"), "w").write(f"{done}/{len(todo)} of this launch done, {bad} failed, {time.time()-t0:.0f}s wall\n")
    print(f"finished: {done} chunks, {bad} failed", flush=True)
main()
