"""Builds all programs into bin/.  Needs gcc and g++ (or set CC and CXX) and a processor with AVX2.   python build.py"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.dirname(os.path.abspath(__file__)); BIN = os.path.join(ROOT, "bin")
A = ["-O3", "-march=haswell"]; F = ["-ffast-math", "-fno-finite-math-only"]; ST = ["-static"] if os.name == "nt" else []
FAST = A + ["-DSKIP=7", "-DHEAD=1", "-DLATE=1", "-DLAZY=1", "-DBUDGET=1", "-DSCORE=1"]; NEW = A + F + ["-DNUDGE=400", "-DDEFL=0.95f", "-DEVERY=10"]
# name: (compiler, flags, source). The names end in .exe on every system, because the runners call them that way.
P = {"rowscore": ("CC", FAST, "speed/fast.c"), "rowscore2": ("CC", FAST, "speed/fast.c"), "rowscore3": ("CC", FAST, "speed/fast.c"),
     "bnb10t": ("CC", NEW, "speed/bnb.c"), "bnb10t_t0": ("CC", NEW + ["-DTCHK=0"], "speed/bnb.c"),
     "rowsearch": ("CC", A, "rowsearch/rowsearch.c"), "hint5": ("CC", FAST, "startcheck/hint.c"),
     "shapes5": ("CXX", A, "startcheck/shapes5.cpp"), "prove5": ("CXX", A, "startcheck/prove5.cpp"), "plain5": ("CXX", A, "startcheck/plain.cpp"),
     "indep": ("CXX", A + F, "indep/indep.cpp")}
def one(name):
    kind, flags, src = P[name]; cc = os.environ.get(kind) or next((c for c in (("gcc", "clang") if kind == "CC" else ("g++", "clang++")) if shutil.which(c)), None)
    if not cc: return f"{name}: no compiler found, set {kind}"
    p = subprocess.run([cc, *flags, *ST, os.path.join(ROOT, "src", src), "-o", os.path.join(BIN, name + ".exe"), "-lm"], capture_output=True, text=True); return f"{name}: " + ("built" if not p.returncode else "FAILED\n" + p.stderr[-1500:])
if __name__ == "__main__":
    os.makedirs(BIN, exist_ok=True)
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(one, P))
    print("\n".join(R)); sys.exit(any(not r.endswith("built") for r in R))
