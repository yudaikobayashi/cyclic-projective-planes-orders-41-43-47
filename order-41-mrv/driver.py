# resumable parallel driver: python driver.py p q nroot workers chunk
# results: run_<p>/w_<lo>.txt with "sol ..." and "done i" lines. done set is the union.
import sys, os, subprocess, glob, time
p, q, nroot, W, chunk = map(int, sys.argv[1:6])
here = os.path.dirname(os.path.abspath(__file__))
rd = os.path.join(here, f"run_{p}"); os.makedirs(rd, exist_ok=True)
def done_set():
    s = set()
    for f in glob.glob(os.path.join(rd, "*.txt")):
        for line in open(f):
            if line.startswith("done "): s.add(int(line.split()[1]))
    return s
done = done_set()
tasks = [lo for lo in range(0, nroot, chunk) if any(i not in done for i in range(lo, min(nroot, lo + chunk)))]
print(f"{len(tasks)} chunks to do", flush=True)
running = []
exe = os.path.join(here, "mrv.exe")
while tasks or running:
    while tasks and len(running) < W:
        lo = tasks.pop(0); hi = min(nroot, lo + chunk)
        # skip already done indices by running each missing index range contiguous (simple: rerun chunk; done lines dedupe)
        out = os.path.join(rd, f"w_{lo}.txt")
        log = open(os.path.join(rd, f"w_{lo}.log"), "w")
        pr = subprocess.Popen(["nice", "-n", "19", exe, str(p), str(q), "run", str(lo), str(hi), out], stdout=log, stderr=subprocess.STDOUT)
        running.append((pr, lo, log))
    time.sleep(2)
    for t in running[:]:
        if t[0].poll() is not None:
            t[2].close(); running.remove(t)
            if t[0].returncode != 0: print("FAIL chunk", t[1], t[0].returncode, flush=True)
    
print("all done", len(done_set()), "of", nroot, flush=True)
