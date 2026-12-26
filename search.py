"""Runs one of the three searches on a part of the starting shapes: those with number = PART (mod PARTS).

  python build.py
  python search.py 1|2|3 PART PARTS [--cmin 4]
      1  combined search (fast.c for one row, then bnb.c)      2  row-by-row search (fast.c)      3  separate search (indep.cpp)
Every shape in 0 <= PART < PARTS gives the complete search. Search 3 does not need the column minimum: --cmin 0 drops it."""
import argparse, gzip, os, subprocess, sys
ROOT = os.path.dirname(os.path.abspath(__file__)); BIN = os.path.join(ROOT, "bin", "")
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument("search", type=int, choices=[1, 2, 3]); ap.add_argument("part", type=int); ap.add_argument("parts", type=int); ap.add_argument("--cmin", default="4"); a = ap.parse_args()
    d = os.path.join(ROOT, "results", f"search{a.search}_{a.part}_of_{a.parts}"); os.makedirs(d, exist_ok=True); f = os.path.join(d, "in"); o = os.path.join(d, "out"); b = gzip.open(os.path.join(ROOT, "data", "start_shapes.s5.gz")).read(); S = range(a.part, len(b) // 64, a.parts); open(f, "wb").write(b"".join(b[64 * i:64 * i + 64] for i in S)); n = len(S)
    for x in os.listdir(d):
        if x != "in": os.remove(os.path.join(d, x))
    c = ["14", "20", "132", "7", a.cmin]
    if a.search == 1:
        t = subprocess.run([sys.executable, os.path.join(ROOT, "src", "speed", "hybrid.py"), *c, "5", f, o, "1", "60", "7"], capture_output=True, text=True, env=dict(os.environ, HBIN=BIN)); L = t.stdout.strip().split("\n"); print(t.stdout.strip()); ok = t.returncode == 0 and L[-1].startswith("finished") and L[0].startswith(f"level 5: {n} shapes,"); g = int(L[-1].split("grids ")[1].split(",")[0]) if ok else -1
    else:
        cmd = [BIN + "rowscore.exe", *c, "0", "5", f, "run", "0", "1", "1", "1e18", "1000000000", o] if a.search == 2 else [BIN + "indep.exe", *c, "5", f, "16", "0", "1", "1e18", "1", "200", o]
        t = subprocess.run(cmd, capture_output=True, text=True); R = [l.split(",") for l in open(o + (".done0.csv" if a.search == 2 else ".done"))]; ok = t.returncode == 0 and sorted(int(x[0]) for x in R) == list(range(n)) and (a.search == 2 or all(x[5] == "1" for x in R)); g = sum(int(x[4]) for x in R)
    print(f"search {a.search}, part {a.part} of {a.parts}: {n} shapes, all finished: {ok}, grids: {g}"); return not ok
if __name__ == "__main__": sys.exit(main())
