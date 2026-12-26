# resumable parallel driver: python driver.py cfg name workers optsPerBatch
# results: run_<name>/b_*.txt with "sol ..." and "done j i" lines; done set = union over files.
import sys, os, subprocess, glob, time
cfg, name, W, per = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
here = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(here, "cyc.exe")
rd = os.path.join(here, f"run_{name}"); os.makedirs(rd, exist_ok=True)
lst = os.path.join(rd, "list.txt")
if not os.path.exists(lst):
    out = subprocess.run([exe, cfg, "list"], capture_output=True, text=True).stdout
    open(lst, "w").write(out)
tasks = [(int(a[1]), int(a[2])) for a in (l.split() for l in open(lst)) if a and a[0] == "task"]
def done_set():
    s = set()
    for f in glob.glob(os.path.join(rd, "b_*.txt")):
        for line in open(f):
            if line.startswith("done "):
                a = line.split()
                if len(a) == 3: s.add((int(a[1]), int(a[2])))
    return s
done = done_set()
todo = [(j, i) for j, R in tasks for i in range(R) if (j, i) not in done]
total = sum(R for j, R in tasks)
print(f"{total} root options, {len(todo)} to do", flush=True)
# batches: runs of consecutive i within j, about `per` options each
batches = []; curb = []; n = 0
k = 0
while k < len(todo):
    j, i = todo[k]; e = k
    while e + 1 < len(todo) and todo[e + 1] == (j, todo[e][1] + 1) and (e - k + 1) < per: e += 1
    curb.append((j, i, todo[e][1] + 1)); n += e - k + 1; k = e + 1
    if n >= per: batches.append(curb); curb = []; n = 0
if curb: batches.append(curb)
stamp = int(time.time())
running = []; bi = 0; fails = 0
while bi < len(batches) or running:
    while bi < len(batches) and len(running) < W:
        tf = os.path.join(rd, f"t_{stamp}_{bi}.tasks")
        open(tf, "w").write("".join(f"{j} {a} {b}\n" for j, a, b in batches[bi]))
        out = os.path.join(rd, f"b_{stamp}_{bi}.txt")
        pr = subprocess.Popen(["nice", "-n", "19", exe, cfg, "batch", tf, out], stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
        running.append((pr, bi, tf)); bi += 1
    time.sleep(1)
    for t in running[:]:
        if t[0].poll() is not None:
            running.remove(t)
            if t[0].returncode != 0: fails += 1; print("FAIL batch", t[1], t[0].returncode, flush=True)
            else: os.remove(t[2])
d = done_set()
print(f"all done: {len([1 for j, R in tasks for i in range(R) if (j, i) in d])} of {total}, fails {fails}", flush=True)
