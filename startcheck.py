"""Repeats the check of the list of starting shapes (PROOF.md, section 3), from data/start_shapes.s5.gz alone.

  python build.py
  python startcheck.py [--jobs 4] [--folder results/startcheck]        about 10 minutes with 4 jobs

1. shapes5 builds every possible 5-row beginning and compares it with the list.
2. prove5 proves, in whole numbers, that each shape missing from the list cannot be completed: three rounds that look at the
   shape without one of its least-weight rows (option 0, 1, 2), then a direct proof for what is left."""
import argparse, gzip, os, shutil, subprocess, sys, time
from array import array
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.dirname(os.path.abspath(__file__)); B = lambda x: os.path.join(ROOT, "bin", x + ".exe"); C = ["14", "20", "132", "7"]
def pipe(hint, check):
    a = subprocess.Popen(hint, stdout=subprocess.PIPE); b = subprocess.run(check, stdin=a.stdout, capture_output=True, text=True); a.stdout.close()
    if a.wait() or b.returncode: sys.exit("FAILED: " + b.stdout + b.stderr)
    return b.stdout.strip()
def ids(files): a = array("I"); [a.frombytes(open(f, "rb").read()) for f in files]; return a
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--jobs", type=int, default=4); ap.add_argument("--folder", default=os.path.join(ROOT, "results", "startcheck")); a = ap.parse_args(); os.makedirs(a.folder, exist_ok=True); p = lambda x: os.path.join(a.folder, x); t0 = time.time()
    with gzip.open(os.path.join(ROOT, "data", "start_shapes.s5.gz")) as f, open(p("list"), "wb") as g: shutil.copyfileobj(f, g, 1 << 22)
    o = subprocess.run([B("shapes5"), *C, "cmp", p("list"), p("open")], capture_output=True, text=True, check=True).stdout; print(o.strip(), flush=True)
    good = "0 breaking a rule, 0 repeated" in o and "in the list but not rebuilt: 0;" in o; missing = os.path.getsize(p("open")) // 20; proved = 0
    for opt in range(3):
        print(f"round {opt + 1}:", subprocess.run([B("prove5"), "group", *C, p("open"), str(opt), p("Q"), p("Y")], capture_output=True, text=True, check=True).stdout.strip(), flush=True)
        with ThreadPoolExecutor(a.jobs) as ex: list(ex.map(lambda j: pipe([B("hint5"), *C, "4", p("Q"), str(j), str(a.jobs), "1"], [B("prove5"), "parent", *C, p("Q"), p("Y"), str(j), str(a.jobs), p(f"left{j}")]), range(a.jobs)))
        y = array("I"); y.frombytes(open(p("Y"), "rb").read()); tried = set(y[1::6]); left = set(ids([p(f"left{j}") for j in range(a.jobs)])); assert left <= tried
        b = open(p("open"), "rb").read(); n = len(b) // 20; keep = [i for i in range(n) if i not in tried or i in left]; open(p("open"), "wb").write(b"".join(b[20 * i:20 * i + 20] for i in keep)); proved += n - len(keep); print(f"round {opt + 1}: {n - len(keep)} proved impossible, {len(keep)} still open ({time.time() - t0:.0f} s)", flush=True)
    b = open(p("open"), "rb").read(); n = len(b) // 20; open(p("last"), "wb").write(b"".join(b[20 * i:20 * i + 20] + bytes(44) for i in range(n)))
    with ThreadPoolExecutor(a.jobs) as ex: list(ex.map(lambda j: pipe([B("hint5"), *C, "5", p("last"), str(j), str(a.jobs), "1"], [B("prove5"), "direct", *C, p("last"), str(j), str(a.jobs), p(f"left{j}")]), range(a.jobs)))
    left = len(ids([p(f"left{j}") for j in range(a.jobs)])); proved += n - left; print(f"direct: {n - left} proved impossible, {left} still open ({time.time() - t0:.0f} s)")
    good &= left == 0 and proved == missing; print(f"{missing} shapes not on the list, {proved} proved impossible.", "START LIST COMPLETE" if good else "START LIST CHECK FAILED"); return not good
if __name__ == "__main__": sys.exit(main())
