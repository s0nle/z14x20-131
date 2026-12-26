"""Tests of the programs.   python build.py, then   python check.py [--jobs 3]      about 1-2 minutes

A  shapes5: the same 5-row shapes as a plain brute force over all multisets of columns
B  searches 2 and 3: the same kinds of grids as rowsearch.c, the program of our earlier record, on small sizes with known values
C  the known 14x20 grid with 131 ones: search 3 finds it again from its 7 heaviest rows
D  grids with 128 and 130 ones made from it: none of their beginnings may be 'proved' impossible by prove5
E  prove5 against plain5 (all 2^20 rows, every column triple one by one) on random shapes of the list"""
import argparse, gzip, itertools, os, random, struct, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT); import zcheck
E = lambda x: os.path.join(ROOT, "bin", x + ".exe"); rec = lambda r: struct.pack("<16I", *(list(r) + [0] * 16)[:16])
def sh(*a): p = subprocess.run(list(map(str, a)), capture_output=True, text=True); assert p.returncode == 0, p.stdout + p.stderr; return p.stdout
def pipe(hint, chk):
    a = subprocess.Popen(list(map(str, hint)), stdout=subprocess.PIPE); b = subprocess.run(list(map(str, chk)), stdin=a.stdout, capture_output=True, text=True); a.stdout.close(); assert a.wait() == 0 and b.returncode == 0, b.stdout; return b.stdout
def grids(f): return [[int(x, 16) for x in l.split()] for l in open(f) if l.strip()]
def kind(rows, n):
    """exact canonical form: refine row and column colours, split the first ambiguous colour in every way, keep the smallest matrix"""
    m = len(rows); M = [[r >> j & 1 for j in range(n)] for r in rows]; best = None
    def refine(rc, cc):
        while True:
            a = [(rc[i], tuple(sorted(cc[j] for j in range(n) if M[i][j]))) for i in range(m)]; b = [(cc[j], tuple(sorted(rc[i] for i in range(m) if M[i][j]))) for j in range(n)]
            ia = {v: k for k, v in enumerate(sorted(set(a)))}; ib = {v: k for k, v in enumerate(sorted(set(b)))}; r2 = [ia[v] for v in a]; c2 = [ib[v] for v in b]
            if len(ia) == len(set(rc)) and len(ib) == len(set(cc)): return r2, c2
            rc, cc = r2, c2
    def go(rc, cc):
        nonlocal best
        rc, cc = refine(rc, cc)
        for is_row, col in ((True, rc), (False, cc)):
            c = {}; [c.setdefault(v, []).append(i) for i, v in enumerate(col)]; amb = [v for v in sorted(c) if len(c[v]) > 1]
            if amb:
                for i in c[amb[0]]: q = [2 * v + 1 for v in col]; q[i] -= 1; go(q, cc) if is_row else go(rc, q)
                return
        ri = sorted(range(m), key=lambda i: rc[i]); ci = sorted(range(n), key=lambda j: cc[j]); t = tuple(tuple(M[i][j] for j in ci) for i in ri)
        if best is None or t < best: best = t
    go([0] * m, [0] * n); return best
def kinds(f, m, n, T):
    G = {tuple(sorted(g)) for g in grids(f)}
    for g in G: M = [[x >> j & 1 for j in range(n)] for x in g]; assert len(g) == m and zcheck.is_valid(M) and zcheck.ones(M) == T
    return {kind(g, n) for g in G}
def A(c):
    m, n, T, rmin = c; tr = [1 << a | 1 << b | 1 << d for a, b, d in itertools.combinations(range(5), 3)]; mp = [[sum((x >> a & 1) << p[a] for a in range(5)) for x in range(32)] for p in itertools.permutations(range(5))]; seen, k = set(), 0
    orbit = lambda cols: {tuple(sorted(M[x] for x in cols)) for M in mp}
    for cols in itertools.combinations_with_replacement(range(32), n):
        w = [sum(x >> a & 1 for x in cols) for a in range(5)]; e, lo = sum(w), min(w)
        if lo < rmin or e + (m - 5) * lo < T or e + (m - 5) * rmin > T or cols in seen or any(sum(x & t == t for x in cols) > 2 for t in tr): continue
        seen |= orbit(cols); k += 1
    with tempfile.TemporaryDirectory() as d:
        sh(E("shapes5"), *c, "list", d + "/s"); got, q = set(), 0
        for r in struct.iter_unpack("<5I", open(d + "/s", "rb").read()): t = tuple(sorted(sum((r[a] >> j & 1) << a for a in range(5)) for j in range(n))); q += t not in got; got |= orbit(t)
        ok = os.path.getsize(d + "/s") == 20 * k and q == k and got == seen
    return ok, f"A {c}: {k} shapes by brute force, same set: {ok}"
def B(c):
    m, n, T, r, cm = c; want = {(8, 9, 45): 4, (8, 9, 46): 0, (10, 11, 64): 1, (10, 11, 65): 0, (6, 6, 26): 1}.get(c[:3])
    with tempfile.TemporaryDirectory() as d:
        sh(E("shapes5"), m, n, T, r, "list", d + "/s"); K = {}
        for name, dep in (("search 3, first weights only", 0), ("search 3, new weights always", 9)): o = sh(E("indep"), *c, 5, d + "/s", 5, 0, 1, "1e18", dep, 0, d + "/i"); assert " 0 stopped" in o; K[name] = kinds(d + "/i.found", m, n, T)
        for name, exe in (("rowsearch", "rowsearch"), ("search 2", "rowscore")): f = d + "/" + exe; sh(E(exe), *c, 0, 3, f, "gen"); sh(E(exe), *c, 0, 3, f, "run", 0, 1, 1, "1e18", 1000000000, f + "o"); K[name] = kinds(f + "o.found0.txt", m, n, T)
    ok = len(set(map(frozenset, K.values()))) == 1 and (want is None or len(K["rowsearch"]) == want); return ok, f"B {c}: {[len(x) for x in K.values()]} kinds of grids" + (f", known: {want}" if want is not None else "") + f", all the same: {ok}"
def known(): M = zcheck.load(os.path.join(ROOT, "grids", "norris_14x20_131.txt")); assert zcheck.is_valid(M) and zcheck.ones(M) == 131 and (len(M), len(M[0])) == (14, 20); return M
def C(_):
    M = known(); random.seed(3); q = random.sample(range(20), 20); g = [sum(x[q[j]] << j for j in range(20)) for x in sorted(M, key=lambda x: -sum(x))]
    with tempfile.TemporaryDirectory() as d: open(d + "/s", "wb").write(rec(g[:7])); sh(E("indep"), 14, 20, 131, min(map(sum, M)), min(map(sum, zip(*M))), 7, d + "/s", 16, 0, 1, "1e18", 1, 200, d + "/o"); K = kinds(d + "/o.found", 14, 20, 131)
    ok = kind(g, 20) in K; return ok, f"C 131-one grid: {len(K)} kinds of grids from its 7 heaviest rows, it is among them: {ok}"
def D(T):
    M0 = known(); random.seed(T); S = []; on = [(i, j) for i in range(14) for j in range(20) if M0[i][j]]; bad = tot = 0
    while len(S) < 150:
        M = [r[:] for r in M0]
        for i, j in random.sample(on, 131 - T): M[i][j] = 0
        assert zcheck.is_valid(M) and zcheck.ones(M) == T
        if min(map(sum, M)) >= 7: p = random.sample(range(20), 20); S.append([sum(M[i][p[j]] << j for j in range(20)) for i in sorted(range(14), key=lambda i: (-sum(M[i]), random.random()))[:5]])
    with tempfile.TemporaryDirectory() as d:
        open(d + "/5", "wb").write(b"".join(struct.pack("<5I", *r) for r in S)); open(d + "/16", "wb").write(b"".join(map(rec, S))); c = (14, 20, T, 7); size = lambda x, k: os.path.getsize(d + x) // k
        for early in (0, 1):
            for o in range(5):
                sh(E("prove5"), "group", *c, d + "/5", o, d + "/Q", d + "/Y")
                if size("/Y", 24): pipe([E("hint5"), *c, 4, d + "/Q", 0, 1, early], [E("prove5"), "parent", *c, d + "/Q", d + "/Y", 0, 1, d + "/L"]); bad += size("/Y", 24) - size("/L", 4); tot += size("/Y", 24)
            pipe([E("hint5"), *c, 5, d + "/16", 0, 1, early], [E("prove5"), "direct", *c, d + "/16", 0, 1, d + "/L"]); bad += 150 - size("/L", 4); tot += 150
    return bad == 0, f"D grids with {T} ones: {tot} checks of beginnings that can be completed, wrongly ruled out: {bad}"
def F(T):
    random.seed(T); b = gzip.open(os.path.join(ROOT, "data", "start_shapes.s5.gz")).read(); S = random.sample(range(len(b) // 64), 25); c = (14, 20, T, 7)
    with tempfile.TemporaryDirectory() as d:
        open(d + "/s", "wb").write(b"".join(b[64 * i:64 * i + 64] for i in S)); h = [E("hint5"), *c, 5, d + "/s", 0, 1, 0]; pipe(h, [E("prove5"), "direct", *c, d + "/s", 0, 1, d + "/L"]); left = {x[0] for x in struct.iter_unpack("<I", open(d + "/L", "rb").read())}; q = [l.split() for l in pipe(h, [E("plain5"), *c, 5, d + "/s", 0, 1]).splitlines()]
    ok = len(q) == 25 and all((int(x[0]) in left) == (x[2] == "0") for x in q); return ok, f"E T={T}: {sum(x[2] == '1' for x in q)} of 25 shapes impossible by the plain check, same verdicts: {ok}"
def job(j): return globals()[j[0]](j[1])
JOBS = [("D", 130), ("F", 130), ("D", 128), ("F", 129), ("C", 0)] + [("B", c) for c in ((10, 11, 64, 4, 4), (10, 11, 65, 5, 5), (8, 9, 45, 3, 3), (8, 9, 46, 4, 4), (8, 9, 44, 4, 4), (7, 7, 33, 4, 4), (7, 6, 28, 3, 3), (6, 6, 24, 3, 3), (6, 6, 26, 3, 3), (6, 5, 20, 3, 3))] + [("A", c) for c in ((7, 4, 12, 1), (7, 5, 17, 2), (8, 5, 24, 2))]
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument("--jobs", type=int, default=3); a = ap.parse_args(); bad = 0
    with ProcessPoolExecutor(a.jobs) as ex:
        for ok, t in ex.map(job, JOBS): bad += not ok; print(t, flush=True)
    print("ALL CHECKS PASSED" if not bad else f"{bad} CHECKS FAILED"); sys.exit(bad > 0)
