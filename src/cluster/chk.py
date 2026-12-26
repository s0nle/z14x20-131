import os, sys, subprocess, time, glob
H = os.path.expanduser(os.environ.get("HB", "~/hb132")); R = os.path.dirname(os.path.abspath(__file__))
M, N, T, A, B, CH = os.environ.get("CASE", "14 20 132 7 4 4800").split(); CH = int(CH)
EXE = H + "/tools/bin/rowscore.exe"; START = os.environ.get("START", H + "/data/s132.s5"); P = R + "/out/c"
def log(s): open(R + "/log.txt", "a").write(time.strftime("%m-%d %H:%M:%S ") + os.environ.get("SLURM_JOB_ID", "-") + " " + s + "\n")
def claim(c):
    try: os.close(os.open(f"{P}.claim{c}", os.O_CREAT | os.O_EXCL)); return True
    except FileExistsError: return False
def run(k):
    log(f"start, {k} processes"); live = {}; c = 0
    while True:
        while len(live) < k and c < CH and not os.path.exists(R + "/STOP") and not glob.glob(H + "/grids/*"):
            if claim(c):
                for e in (f".done{c}.csv", f".found{c}.txt"):
                    if os.path.exists(P + e): os.remove(P + e)
                live[c] = subprocess.Popen([EXE, M, N, T, A, B, "0", "5", START, "run", str(c), str(CH), "2026", "1e18", "1000000000", P], stdout=subprocess.DEVNULL)
            c += 1
        if not live: break
        for x, p in list(live.items()):
            if p.poll() is None: continue
            del live[x]
            if p.returncode: log(f"PROBLEM chunk {x}: exit {p.returncode}"); continue
            if os.path.getsize(f"{P}.found{x}.txt"): log(f"GRID FOUND in chunk {x}")
            open(f"{P}.ok{x}", "w").close()
        time.sleep(1)
    log("nothing left to start here")
def status():
    n = os.path.getsize(START) // 64; ok = [int(f.rsplit("ok", 1)[1]) for f in glob.glob(P + ".ok*")]; seen = set(); lines = g = 0; cpu = 0.0
    for c in ok:
        for l in open(f"{P}.done{c}.csv"): x = l.split(","); seen.add(int(x[0])); lines += 1; cpu += float(x[1]); g += int(x[4])
    print(f"{len(ok)} of {CH} chunks, {lines} of {n} shapes, grids {g}, cpu {cpu / 3600:.1f} core-hours")
    if len(ok) == CH: print(f"FINAL: every shape exactly once {lines == n and seen == set(range(n))}, grids {g}")
os.makedirs(R + "/out", exist_ok=True)
if sys.argv[1] == "run": run(int(sys.argv[2]))
elif sys.argv[1] == "reset": [os.remove(f) for f in glob.glob(P + ".claim*") if not os.path.exists(f.replace(".claim", ".ok"))]
else: status()
