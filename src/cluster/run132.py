"""14x20 / 132 (rows >= 7, columns >= 4) on Hummingbird with the combined method (hybrid.py). Start shapes: data/s132.s5 (5 rows each).
Start shape i belongs to chunk i mod CH. Any number of copies of this runner (one per node) take chunks by creating results/c<k>.claim
(atomic); a chunk counts only when results/c<k>.ok exists. A file STOP stops new chunks.
  python3 run132.py run <processes>     work until no chunk is left
  python3 run132.py reset               (only when no job is running) remove claims of unfinished chunks, so they are redone
  python3 run132.py status              chunks done, grids, cpu so far, and the final check when all are done"""
import os, sys, subprocess, time, hashlib, glob
R = os.path.dirname(os.path.abspath(__file__)); CH = 1600; T, RMIN, CMIN, S, LIM = "132", "7", "4", "5", "60"
START = os.path.join(R, "data", "s132.s5"); RES = os.path.join(R, "results"); WORK = os.path.join(R, "work"); STOP = os.path.join(R, "STOP")
def log(s):
    with open(os.path.join(R, "logs", "run132.log"), "a") as f: f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + os.environ.get("SLURM_JOB_ID", "-") + " " + s + "\n")
def claim(c):
    try: os.close(os.open(os.path.join(RES, f"c{c}.claim"), os.O_CREAT | os.O_EXCL | os.O_WRONLY)); return True
    except FileExistsError: return False
def run(np_):
    b = open(START, "rb").read(); N = len(b) // 64; host = os.uname().nodename; log(f"start on {host} with {np_} processes; {N} start shapes")
    env = dict(os.environ, HBIN=os.path.join(R, "tools", "bin") + "/"); live = {}; nxt = 0
    while True:
        while len(live) < np_ and not os.path.exists(STOP):
            while nxt < CH and (os.path.exists(os.path.join(RES, f"c{nxt}.ok")) or not claim(nxt)): nxt += 1
            if nxt >= CH: break
            c = nxt; nxt += 1; d = os.path.join(WORK, f"c{c}"); os.makedirs(d, exist_ok=True)
            for x in os.listdir(d): os.remove(os.path.join(d, x))
            cf = os.path.join(d, "in.bin"); open(cf, "wb").write(b"".join(b[i * 64:i * 64 + 64] for i in range(c, N, CH)))
            out = open(os.path.join(d, "out.txt"), "w")
            live[c] = (subprocess.Popen([sys.executable, "-u", os.path.join(R, "src", "speed", "hybrid.py"), "14", "20", T, RMIN, CMIN, S, cf, os.path.join(d, "o"), "1", LIM, "7"], stdout=out, stderr=subprocess.STDOUT, env=env), out, len(range(c, N, CH)))
        if not live: break
        for c, (p, out, n) in list(live.items()):
            if p.poll() is None: continue
            del live[c]; out.close(); d = os.path.join(WORK, f"c{c}"); t = open(os.path.join(d, "out.txt")).read(); L = t.strip().splitlines()
            good = p.returncode == 0 and L and L[-1].startswith("finished") and "FATAL" not in t and L[0].startswith(f"level 5: {n} shapes,") and all("every kept shape once: True" in l for l in L[:-1])
            if not good: log(f"PROBLEM chunk {c}: exit {p.returncode}: {t[-300:]!r}"); continue      # its claim stays; 'reset' makes it redo
            g = int(L[-1].split("grids ")[1].split(",")[0])
            if g:
                log(f"GRID FOUND in chunk {c}"); os.makedirs(os.path.join(R, "grids"), exist_ok=True)
                for f in glob.glob(os.path.join(d, "o.L*.found*.txt")): open(os.path.join(R, "grids", f"c{c}_" + os.path.basename(f)), "w").write(open(f).read())
            open(os.path.join(RES, f"c{c}.ok.tmp"), "w").write(f"{n} {g} {L[-1]}\n" + "\n".join(L[:-1]) + "\n"); os.replace(os.path.join(RES, f"c{c}.ok.tmp"), os.path.join(RES, f"c{c}.ok"))
            for x in os.listdir(d): os.remove(os.path.join(d, x))
            os.rmdir(d)
        time.sleep(1)
    log("no chunk left to start here" + (" (STOP)" if os.path.exists(STOP) else ""))
def status():
    N = os.path.getsize(START) // 64; ok = {int(os.path.basename(f)[1:-3]): open(f).readline().split() for f in glob.glob(os.path.join(RES, "c*.ok"))}
    n = sum(int(v[0]) for v in ok.values()); g = sum(int(v[1]) for v in ok.values())
    cpu = sum(float(x) for v in ok.values() for x in (v[v.index("steps") + 1].rstrip("s"), v[v.index("search") + 1])) if ok else 0
    print(f"{len(ok)} of {CH} chunks done, {n} of {N} start shapes, grids {g}, cpu so far {cpu / 3600:.1f} core-hours; claimed but not done: {len(glob.glob(os.path.join(RES, 'c*.claim'))) - len(ok)}")
    if len(ok) == CH: print(f"FINAL: every chunk once {sorted(ok) == list(range(CH))}, shapes {n} == {N}: {n == N}, grids {g}; start file sha256 {hashlib.sha256(open(START, 'rb').read()).hexdigest()}")
if __name__ == "__main__":
    for x in (RES, WORK, os.path.join(R, "logs")): os.makedirs(x, exist_ok=True)
    if sys.argv[1] == "run": run(int(sys.argv[2]))
    elif sys.argv[1] == "reset":
        k = 0
        for f in glob.glob(os.path.join(RES, "c*.claim")):
            if not os.path.exists(f[:-6] + ".ok"): os.remove(f); k += 1
        print("removed", k, "claims of unfinished chunks")
    else: status()
