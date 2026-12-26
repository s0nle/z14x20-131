"""Checks that the files in data/ are complete and add up to the published totals, that the 131-one matrix is valid, and that the sources
are the ones named here. It checks the records of the runs; it does not repeat a search.      python verify_data.py      (about a minute)"""
import csv, gzip, hashlib, os, re, sys
from concurrent.futures import ProcessPoolExecutor
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT); import zcheck
N = 5215764; LIST = "b9922218e07e524cbd54cfeeda6b1bee05a3ede4343415d2df20bc42e6a804cb"; D = lambda x: os.path.join(ROOT, "data", x)
SOURCES = {
    "src/cluster/build.sh": "c45c004d5d704e71ba86b94125d39344fc2866f3b79bfc7922abb3e4701d3ea6",
    "src/cluster/chk.py": "dcb75384d06540e7c9ad61e63453d410f9e59e904d6a87464c194492a52d7ca3",
    "src/cluster/job.sh": "9efc80b281488f00fc6f40d06bd71f7e3ec384261f51b2805b3f9cfb4be6c468",
    "src/cluster/job132.sh": "64e735ff065dfedd0a05cdbb8de8f013d9ef80b3692a8c6fe75f4ea73375e93c",
    "src/cluster/run132.py": "e64716be433172918bb3260fa4ff1b65bc4627f6cb460d0ad01190f311677ed4",
    "src/indep/indep.cpp": "fecaf4fcfdff7051bb18e3ca3a1c8f9aaa90d87dffe1aabff86083594e633672",
    "src/rowsearch/rowsearch.c": "ef72ce5db576b86a14e0478bdfb71741f2d2419cbf63741fcb3c392c598dd67b",
    "src/speed/bnb.c": "0d020f856352d11816e4d8d44f6433b22afd0784fbd4294e8543707edbe79589",
    "src/speed/fast.c": "1310daeed7b8c42af3ac52d10e2a81be8f33ca5fcf645bbb0f8a3d2254a4945c",
    "src/speed/hybrid.py": "445f93decc49868ca07c9689451986dc3d07b78d64fc442da120ca4159951311",
    "src/speed/score.h": "5ab84652907772cf05d0c544a5ad55a2ddfc4cb387995426ebb88187b49a4696",
    "src/startcheck/hint.c": "cdd33db1ea7564f34aed0fee07bbcc4eb06983b8ebec2da283e3f04f8b5a8994",
    "src/startcheck/plain.cpp": "9d34d484086b6bf3dead9b772284da257eefdf1d6c226cfe7185c354055209bc",
    "src/startcheck/prove5.cpp": "91a81bd871066bb86c6ad6b1e7a4aa20b1e45fbe1eb176b0c87e629f1bfc3f85",
    "src/startcheck/shapes5.cpp": "ac8d1d26770bd01d3f7c018059744bcf1814dc4ddec26c8155cb0d12d38082a6",
}
def start():
    h, n = hashlib.sha256(), 0
    with gzip.open(D("start_shapes.s5.gz")) as f:
        while b := f.read(1 << 22): h.update(b); n += len(b)
    ok = n == 64 * N and h.hexdigest() == LIST; return ok, f"starting shapes: {n // 64}, sha256 as used on the cluster: {h.hexdigest() == LIST}"
def search1():
    R = list(csv.DictReader(gzip.open(D("search1_chunks.csv.gz"), "rt"))); ok = [int(r["chunk"]) for r in R] == list(range(1600)) and all(int(r["shapes"]) == len(range(c, N, 1600)) for c, r in enumerate(R)); cpu = 0.0
    for r in R:
        *L, last = r["log"].split(" | "); m = re.fullmatch(r"finished: grids 0, \d+ s; cpu: old steps (\d+) s \(one process\), new search (\d+) s", last); ok &= bool(m) and L[0].startswith(f"level 5: {r['shapes']} shapes,") and all("every kept shape once: True, grids 0," in x for x in L); cpu += int(m[1]) + int(m[2]) if m else 0
    n, g = sum(int(r["shapes"]) for r in R), sum(int(r["grids"]) for r in R); ok &= n == N and g == 0; return ok, f"search 1: {len(R)} chunks, {n} shapes, grids {g}, {cpu / 3600:.1f} core-hours, complete: {ok}"
def search2():
    n = g = 0; t = 0.0; ok = True
    with gzip.open(D("search2_shapes.csv.gz"), "rt") as f:
        ok &= f.readline().strip() == "shape,seconds,rows_tried,grids"
        for l in f: a, b, _, d = l.split(","); ok &= int(a) == n; n += 1; t += float(b); g += int(d)
    ok &= n == N and g == 0; return ok, f"search 2: {n} shapes, each exactly once, grids {g}, {t / 3600:.0f} core-hours, complete: {ok}"
def search3():
    R = list(csv.DictReader(open(D("search3_sample.csv")))); S = {int(r["shape"]) for r in R}; g = sum(int(r["grids"]) for r in R); ok = len(S) == len(R) == 1000 and all(0 <= s < N for s in S) and all(r["finished"] == "1" for r in R) and g == 0
    return ok, f"search 3: random sample of {len(S)} shapes, all finished, grids {g}, {sum(float(r['seconds']) for r in R) / 3600:.2f} core-hours: {ok}"
def lower(): M = zcheck.load(os.path.join(ROOT, "grids", "norris_14x20_131.txt")); ok = (len(M), len(M[0]), zcheck.ones(M), zcheck.is_valid(M), zcheck.is_valid(zcheck.transpose(M))) == (14, 20, 131, True, True); return ok, f"known 14x20 matrix with {zcheck.ones(M)} ones and no 3x3 of ones: {ok}"
def sources(): bad = [k for k, v in SOURCES.items() if hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() != v]; return bool(SOURCES) and not bad, f"{len(SOURCES)} source files, different: {bad or 'none'}"
def consequences():
    U = {(14, 20): 131}; new = {(14, 21): 137, (14, 22): 143, (14, 23): 149, (15, 20): 140, (15, 21): 146, (15, 22): 152, (15, 23): 158, (16, 20): 149, (16, 21): 155, (16, 22): 162}
    for m, n in sorted(new):                                        # T ones are impossible if a lightest line leaves more than the smaller size allows
        B = [(U[p], k) for p, k in (((m - 1, n), m), ((m, n - 1), n)) if p in U]; T = min(b for b, _ in B)
        while not any(T + 1 - (T + 1) // k > b for b, k in B): T += 1
        U[m, n] = T
    del U[14, 20]; return U == new, f"consequences for {len(new)} larger sizes: {U == new}"
def call(n): return globals()[n]()
if __name__ == "__main__":
    good = True
    with ProcessPoolExecutor(3) as ex:
        for ok, t in ex.map(call, ["search2", "start", "search1", "search3", "lower", "consequences", "sources"]): good &= ok; print(t, flush=True)
    print("ALL DATA CHECKS PASSED" if good else "DATA CHECKS FAILED"); sys.exit(not good)
