"""Sound CEGAR for 'K x K admits a cover by k contiguity domains'.

Outer CP-SAT: k facet classes (partition), each class must
  (a) pass the Z2-winding test (pr1*u + pr2*u is a coboundary on the class's
      1-skeleton, for every u in a basis of H^1(K;Z2)) -- necessary, Lemma 'winding';
  (b) contain no rigid graph Gamma_w / transpose (Thm 'rigid graphs');
  (c) contain no learned set, where a set is learned ONLY if ccbfs proved it rigid
      exactly (contiguity class exhausted) -- so learned clauses hold for every
      chain length.
Inner: bounded-length chain search (CP-SAT) per class. SAT -> explicit chain.
UNSAT -> core -> minimise -> ccbfs exact decision.
Outer UNSAT => no k-cover for chains of ANY length (modulo solver trust).
All inner chains found are re-verified by verify_chain.
"""
import json
import sys
import time
from itertools import combinations

from ortools.sat.python import cp_model

from sc import Complex, Product, COMPLEXES, z2_cocycle, u_of, nondecreasing_simplicial_maps, graph_facet_sets
from exact import decide, decide_chain

LOG = None


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    if LOG:
        LOG.write(s + "\n"); LOG.flush()


# ---------------------------------------------------------------- inner
def chain_model(P, fids, L, use_assump=False):
    K = P.K; n = K.n
    pts = sorted({x for f in fids for x in P.facets[f]})
    m = cp_model.CpModel()
    b = {}
    for i in range(1, L):
        for p in pts:
            lits = [m.NewBoolVar("") for _ in range(n)]
            m.AddExactlyOne(lits)
            for v in range(n):
                b[i, p, v] = lits[v]
    act = {}
    for f in fids:
        if use_assump:
            act[f] = m.NewBoolVar(f"a{f}")
        sig = P.facets[f]
        for i in range(L):
            # union of images of maps i and i+1 on sig
            const = set()
            y = {}
            for v in range(n):
                srcs = []
                for j in (i, i + 1):
                    for p in sig:
                        if j == 0:
                            if P.p1(p) == v:
                                const.add(v)
                        elif j == L:
                            if P.p2(p) == v:
                                const.add(v)
                        else:
                            srcs.append(b[j, p, v])
                if v in const:
                    y[v] = True
                elif srcs:
                    yv = m.NewBoolVar("")
                    for s in srcs:
                        m.AddImplication(s, yv)
                    y[v] = yv
                else:
                    y[v] = False
            for N in K.minnon:
                lits = []
                dead = False
                for v in N:
                    if y[v] is True:
                        continue
                    if y[v] is False:
                        dead = True; break
                    lits.append(y[v].Not())
                if dead:
                    continue
                if use_assump:
                    lits.append(act[f].Not())
                if not lits:
                    m.AddBoolOr([m.NewConstant(0)])  # unconditional contradiction
                else:
                    m.AddBoolOr(lits)
    return m, b, pts, act


def find_chain(P, fids, L, tmax=60, workers=8):
    m, b, pts, _ = chain_model(P, fids, L)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tmax
    s.parameters.num_workers = workers
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        n = P.K.n
        maps = [{p: P.p1(p) for p in pts}]
        for i in range(1, L):
            maps.append({p: next(v for v in range(n) if s.Value(b[i, p, v])) for p in pts})
        maps.append({p: P.p2(p) for p in pts})
        return "SAT", maps
    if st == cp_model.INFEASIBLE:
        return "UNSAT", None
    return "UNKNOWN", None


def verify_chain(P, fids, maps):
    K = P.K
    for f in fids:
        sig = P.facets[f]
        for i in range(len(maps)):
            if not K.is_face({maps[i][p] for p in sig}):
                return False
        for i in range(len(maps) - 1):
            if not K.is_face({maps[i][p] for p in sig} | {maps[i + 1][p] for p in sig}):
                return False
    for p in maps[0]:
        if maps[0][p] != P.p1(p) or maps[-1][p] != P.p2(p):
            return False
    return True


def reduce_chain(maps):
    out = [maps[0]]
    for mp in maps[1:]:
        if mp != out[-1]:
            out.append(mp)
    return out


def sims_of(P, fids):
    return [P.facets[f] for f in fids]


def exact_rigid(P, fids, limit):
    r, info = decide(P, sims_of(P, fids), limit=limit)
    return r


def minimise_rigid(P, fids, limit=300_000):
    """Deletion-based minimisation keeping exact rigidity (ccbfs). fids must be RIGID."""
    cur = list(fids)
    i = 0
    while i < len(cur):
        trial = cur[:i] + cur[i + 1:]
        if trial and exact_rigid(P, trial, limit) == "RIGID":
            cur = trial
        else:
            i += 1
    return cur


def core_by_bfs(P, fids, limit=300_000):
    """Try to get an exactly rigid subset: grow from the class by greedy shrinking.
    First check the whole class; if its pr1- or pr2-class is small, it is RIGID."""
    r = exact_rigid(P, fids, limit)
    if r == "RIGID":
        return minimise_rigid(P, fids, limit)
    return None


def core_by_sat(P, fids, L, tmax=60):
    m, b, pts, act = chain_model(P, fids, L, use_assump=True)
    for f in fids:
        m.AddAssumption(act[f])
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tmax
    s.parameters.num_workers = 1
    st = s.Solve(m)
    if st != cp_model.INFEASIBLE:
        return None
    core_idx = set(s.SufficientAssumptionsForInfeasibility())
    core = [f for f in fids if act[f].Index() in core_idx]
    # deletion minimisation at bound L
    i = 0
    while i < len(core):
        trial = core[:i] + core[i + 1:]
        if trial and find_chain(P, trial, L, tmax=tmax, workers=4)[0] == "UNSAT":
            core = trial
        else:
            i += 1
    return core


# ---------------------------------------------------------------- outer
class Outer:
    def __init__(self, P, k, extra_rigid=()):
        self.P = P; self.k = k
        K = P.K
        m = cp_model.CpModel()
        self.m = m
        self.x = [[m.NewBoolVar(f"x{f}_{j}") for j in range(k)] for f in range(P.nf)]
        for f in range(P.nf):
            m.AddExactlyOne(self.x[f])
        # simplex presence: edges & triangles needed by constraints
        self.fac_of_simplex = {}
        for f, sig in enumerate(P.facets):
            for r in (2, 3):
                for c in combinations(sig, r):
                    self.fac_of_simplex.setdefault(c, []).append(f)
        self.pres = {}
        # winding potentials
        us = z2_cocycle(K)
        for ui, u in enumerate(us):
            for j in range(k):
                pot = {p: m.NewBoolVar("") for p in P.pts}
                for e in P.edges:
                    a, bb = e
                    c = u_of(u, P.p1(a), P.p1(bb)) ^ u_of(u, P.p2(a), P.p2(bb))
                    pe = self.present(e, j)
                    # pe -> pot[a] xor pot[b] == c
                    if c == 0:
                        m.Add(pot[a] == pot[bb]).OnlyEnforceIf(pe)
                    else:
                        m.Add(pot[a] != pot[bb]).OnlyEnforceIf(pe)
        # rigid graphs
        ng = 0
        for w in nondecreasing_simplicial_maps(K):
            for T in (False, True):
                self.forbid_simplices(graph_facet_sets(P, w, T)); ng += 1
        for Z in extra_rigid:
            self.forbid_facets(Z)
        # symmetry: facet 0 in class 0
        m.Add(self.x[0][0] == 1)
        self.ngraphs = ng

    def present(self, simp, j):
        key = (simp, j)
        if key not in self.pres:
            v = self.m.NewBoolVar("")
            fs = self.fac_of_simplex[simp]
            self.m.AddBoolOr([self.x[f][j] for f in fs]).OnlyEnforceIf(v)
            for f in fs:
                self.m.AddImplication(self.x[f][j], v)
            self.pres[key] = v
        return self.pres[key]

    def forbid_simplices(self, sims):
        for j in range(self.k):
            self.m.AddBoolOr([self.present(tuple(s), j).Not() for s in sims])

    def forbid_facets(self, fids):
        for j in range(self.k):
            self.m.AddBoolOr([self.x[f][j].Not() for f in fids])

    def solve(self, tmax, workers, hint=None):
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tmax
        s.parameters.num_workers = workers
        if hint:
            self.m.ClearHints()
            for f, j in hint.items():
                for jj in range(self.k):
                    self.m.AddHint(self.x[f][jj], 1 if jj == j else 0)
        st = s.Solve(self.m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            cls = [[] for _ in range(self.k)]
            for f in range(self.P.nf):
                for j in range(self.k):
                    if s.Value(self.x[f][j]):
                        cls[j].append(f)
            return "SAT", cls, s.WallTime()
        return s.StatusName(st), None, s.WallTime()


def run(name, k, Ls=(6, 10, 16), iters=200, tout=600, workers=int(__import__("os").environ.get("SCW", "8")), out="results"):
    global LOG
    import os
    os.makedirs(out, exist_ok=True)
    LOG = open(f"{out}/cegar_{name}_k{k}.log", "a")
    K = Complex(COMPLEXES[name]); P = Product(K)
    learned_path = f"{out}/learned_rigid_{name}.json"
    learned = json.load(open(learned_path)) if os.path.exists(learned_path) else []
    learned = [l for l in learned if l.get("verdict") == "RIGID"]
    O = Outer(P, k, [l["facets"] for l in learned])
    log(f"== {name} k={k} facets={P.nf} graphs={O.ngraphs} learned={len(learned)} t={time.ctime()}")
    hint = None
    t0 = time.time()
    for it in range(iters):
        st, cls, wt = O.solve(tout, workers, hint)
        log(f"it {it} outer {st} {wt:.1f}s total {time.time()-t0:.0f}s")
        if st != "SAT":
            json.dump({"name": name, "k": k, "outer": st, "iters": it, "learned": len(learned)},
                      open(f"{out}/verdict_{name}_k{k}.json", "w"))
            return st
        newl = 0
        chains = []
        allok = True
        for j, fids in enumerate(cls):
            if not fids:
                chains.append(None); continue
            got = None
            rx, mx = decide_chain(P, fids, limit=1_000_000)
            if rx == "DOMAIN":
                assert verify_chain(P, fids, mx)
                got = mx
                log(f"  class {j}: {len(fids)} facets DOMAIN (exact collapse+BFS) chain {len(got)-1} links")
            if got is None and rx != "RIGID":
                for L in Ls:
                    r, maps = find_chain(P, fids, L, tmax=120, workers=workers)
                    if r == "SAT":
                        maps = reduce_chain(maps)
                        assert verify_chain(P, fids, maps)
                        got = maps
                        log(f"  class {j}: {len(fids)} facets DOMAIN chain {len(got)-1} links")
                        break
            if got is not None:
                chains.append(got)
                continue
            allok = False
            chains.append(None)
            core = None; how = None
            if rx == "RIGID":
                core = minimise_rigid(P, fids); how = "class-bfs"
            else:
                for Lc in (Ls[-1], 2 * Ls[-1]):
                    c2 = core_by_sat(P, fids, Lc)
                    if c2 is None:
                        log(f"  class {j}: no SAT core at L={Lc}")
                        continue
                    r2, m2 = decide_chain(P, c2, limit=3_000_000)
                    if r2 == "RIGID":
                        core = minimise_rigid(P, c2); how = f"sat{Lc}-bfs"; break
                    rec = {"facets": c2, "verdict": r2, "L": Lc}
                    if r2 == "DOMAIN":
                        assert verify_chain(P, c2, m2)
                        rec["chain_links_found"] = len(m2) - 1
                        log(f"  [note] class {j}: {len(c2)}-facet set with no chain <= {Lc} links IS a domain "
                            f"(explicit verified chain, {len(m2)-1} links): bounded-L learning would be unsound")
                    else:
                        log(f"  class {j}: SAT-core {len(c2)} (no chain <= {Lc}) undecided by BFS: {r2}")
                    learned.append(rec); json.dump(learned, open(learned_path, "w"))
            if core is not None:
                rec = {"facets": core, "verdict": "RIGID", "how": how}
                learned.append(rec); newl += 1
                json.dump(learned, open(learned_path, "w"))
                O.forbid_facets(core)
                log(f"  class {j}: {len(fids)} facets not a domain; learned RIGID core {len(core)} ({how})")
            else:
                log(f"  class {j}: {len(fids)} facets not chained; no exact core")
        if allok:
            cert = {"name": name, "k": k, "classes": cls,
                    "chains": [[{str(p): v for p, v in mp.items()} for mp in ch] for ch in chains]}
            json.dump(cert, open(f"{out}/cover_{name}_k{k}.json", "w"))
            log(f"FOUND {k}-cover of {name}: SC_strict <= {k-1}")
            return "COVER"
        if newl == 0:
            log("  no new exact cut this iteration; stopping (would need unsound learning)")
            return "STUCK"
        hint = {f: j for j, fids in enumerate(cls) for f in fids}
    return "ITERS"


if __name__ == "__main__":
    name = sys.argv[1]; k = int(sys.argv[2])
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    print(run(name, k, iters=iters))
