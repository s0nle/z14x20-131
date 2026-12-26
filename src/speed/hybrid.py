"""Combined search, for one file of start shapes (S rows each), without changing either program:
  1. old orderly step (rowscore3 'live'): keep only shapes that have at least one (S+1)-row child; the rest are finished by the old program's own rule
  2. new search (bnb10t) on the kept shapes, with a time limit per shape
  3. shapes that hit the limit: split into their (S+1)-row children (rowscore2 'kids') and go back to 1 with S+1
     (from LAST rows on there is no time limit)
Every shape ends in exactly one of: no child (step 1), finished by the new search (step 2), or split (step 3, then its children are handled).
usage: hybrid.py m n T rmin cmin S shapes out_prefix workers limit_s [LAST]
prints one line per level and a final line; grids are written by bnb to out_prefix.L<level>.grids*.txt"""
import sys, os, glob, subprocess, time
m, n, T, rmin, cmin, S, src, out, workers, lim = sys.argv[1:11]; S = int(S); workers = int(workers); LAST = min(int(sys.argv[11]) if len(sys.argv) > 11 else int(m) - 4, int(m) - 3, 7)                     # the old step's exact canonical form handles at most 8 rows
BIN = os.environ.get("HBIN", "bin/")
def rec(f): b = open(f, "rb").read(); return [b[i:i + 64] for i in range(0, len(b), 64)]
def bnb(f, k, o, limit):
    for x in glob.glob(o + ".*"): os.remove(x)
    P = [subprocess.Popen([BIN + os.environ.get("BNB", "bnb10t.exe"), m, n, T, rmin, str(k), f, str(w), str(workers), "1", "1e18", "100000000", o, limit], stdout=subprocess.DEVNULL) for w in range(workers)]
    if any(p.wait() for p in P): sys.exit("bnb failed")
    return [l.strip().split(",") for g in glob.glob(o + ".done*.csv") for l in open(g)]
cur, k, t0, grids, total = src, S, time.time(), 0, {}; told = tnew = 0.0
while True:
    shapes = rec(cur)
    if not shapes: break
    live = f"{out}.live{k}"; ta = time.time()
    if k + 1 <= min(8, int(m) - 2):                                           # the old program's step works only while 2 or more rows are left after it
        g = subprocess.run([BIN + os.environ.get("HLIVE", "rowscore3.exe"), m, n, T, rmin, cmin, "0", str(k + 1), live, "live", cur], capture_output=True, text=True)
        if g.returncode: sys.exit("live failed " + g.stdout + g.stderr)
    else: open(live, "wb").write(b"".join(shapes))
    told += time.time() - ta; L = rec(live); limit = lim if k < LAST else "1e9"
    first = k == S and os.environ.get("HSPLIT0") == "1"                  # split every kept start shape at once, no new search at the first level
    R = [[str(i), "0", "0", "0", "0", "1"] for i in range(len(L))] if first else bnb(live, k, f"{out}.L{k}", limit) if L else []; tnew += sum(float(x[1]) for x in R)
    ids = [int(x[0]) for x in R]; ok = sorted(ids) == list(range(len(L)))
    ab = sorted(int(x[0]) for x in R if x[5] == "1"); gr = sum(int(x[4]) for x in R); grids += gr
    print(f"level {k}: {len(shapes)} shapes, {len(L)} with children, new search done {len(R) - len(ab)}, split {len(ab)}, every kept shape once: {ok}, grids {gr}, "
          f"cpu {sum(float(x[1]) for x in R):.0f} s, {time.time() - t0:.0f} s so far", flush=True)
    if not ok: sys.exit("FATAL: a kept shape is missing or repeated")
    if not ab: break
    sp = f"{out}.split{k}"; open(sp, "wb").write(b"".join(L[i] for i in ab))
    ta = time.time(); nxt = f"{out}.in{k + 1}"; g = subprocess.run([BIN + "rowscore2.exe", m, n, T, rmin, cmin, "0", str(k + 1), nxt, "kids", sp], capture_output=True, text=True)
    if g.returncode: sys.exit("kids failed")
    told += time.time() - ta
    cur, k = nxt, k + 1
print(f"finished: grids {grids}, {time.time() - t0:.0f} s; cpu: old steps {told:.0f} s (one process), new search {tnew:.0f} s", flush=True)
