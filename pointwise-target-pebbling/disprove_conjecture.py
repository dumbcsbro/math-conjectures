#!/usr/bin/env python3
"""
Clean, self-contained disproof of the Pointwise Weak & Strong Multi-Target
Graph Pebbling Conjectures for D = e_0 + e_1 + e_2.

Verifies two counterexamples:
  1. n = 15, |E| = 21 (minimal counterexample; targets 0 and 2 share hubs)
  2. n = 18, |E| = 27 (strictly private hubs; no twin targets, no shared hubs)

For each instance, the script proves with 100% exact arithmetic:
  (A) C sequentially solves all three UNASSISTED lifts 3e_0, 3e_1, 3e_2
      (hence also all three ASSISTED lifts C_r -> 3e_r).
  (B) LP_D is feasible via exact Fraction arithmetic (cost = 9).
  (C) IP_D is INFEASIBLE via exact potential tightness Phi_T(C) == Phi_T(D) == 3
      and exhaustive integer enumeration of all zero-loss cell-to-hub flows.
  (D) Optional independent SciPy HiGHS cross-check (presolve=False).
"""

from collections import deque
from fractions import Fraction
from itertools import product

try:
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csc_matrix
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False


def bfs_distances(n, edges, sources):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist = [-1] * n
    q = deque(sources)
    for s in sources:
        dist[s] = 0
    while q:
        u = q.popleft()
        for v in adj[u]:
            if dist[v] == -1:
                dist[v] = dist[u] + 1
                q.append(v)
    return dist, adj


def check_sequential_pebbling(edges, C, demand, moves):
    """Simulate a move sequence step-by-step and verify every firing is legal."""
    edge_set = {(min(u, v), max(u, v)) for u, v in edges}
    cur = list(C)
    for step, (u, v) in enumerate(moves):
        assert (min(u, v), max(u, v)) in edge_set, f"Step {step}: invalid edge {(u, v)}"
        assert cur[u] >= 2, f"Step {step}: vertex {u} has {cur[u]} < 2 pebbles"
        cur[u] -= 2
        cur[v] += 1
    for v, req in demand.items():
        assert cur[v] >= req, f"Target {v} ended with {cur[v]} < {req}"
    return cur


def check_exact_lp_witness(n, C, demand, lift_moves_list):
    """Average the 3 unassisted lifts with weight 1/3 in exact Fraction arithmetic."""
    w = Fraction(1, len(lift_moves_list))
    flow = {}
    for moves in lift_moves_list:
        for u, v in moves:
            flow[(u, v)] = flow.get((u, v), Fraction(0)) + w

    bal = [Fraction(C[v]) for v in range(n)]
    cost = Fraction(0)
    for (u, v), f in flow.items():
        assert f >= 0
        bal[u] -= 2 * f
        bal[v] += f
        cost += f

    for v in range(n):
        req = Fraction(demand.get(v, 0))
        assert bal[v] >= req, f"LP failed at vertex {v}: {bal[v]} < {req}"
    return cost


def prove_ip_infeasible_exact(n, edges, C, demand):
    """
    Pure-integer proof that IP_D has NO solution:
      Let Phi_T(v) = 2^{-d_T(v)}. Every arc (u -> v) satisfies
      Phi_T(v) - 2 * Phi_T(u) <= 0, with equality iff d_T(v) == d_T(u) - 1.
      Therefore, if Phi_T(C) == Phi_T(D), EVERY feasible flow m >= 0 must:
        1. satisfy exact vertex equality (partial_2 m)_v == D(v) - C(v), and
        2. place positive flow ONLY on strictly distance-decreasing arcs.
      With C(hub) = 0 and C(cell) = 2, each distance-2 cell must send exactly
      1 unit to one of its distance-1 hub neighbors, and each hub must receive
      an even total inflow and forward half of it integrally to its target(s).
    """
    targets = sorted(demand.keys())
    dist, adj = bfs_distances(n, edges, targets)
    assert all(d >= 0 for d in dist), "Graph must be connected to targets"
    assert max(dist) == 2

    phi_C = sum(Fraction(C[v], 2 ** dist[v]) for v in range(n))
    phi_D = sum(Fraction(req, 2 ** dist[v]) for v, req in demand.items())
    assert phi_C == phi_D, f"Potential not tight: {phi_C} != {phi_D}"

    hubs = [v for v in range(n) if dist[v] == 1]
    cells = [v for v in range(n) if dist[v] == 2]
    assert all(C[h] == 0 for h in hubs)
    assert all(C[u] == 2 for u in cells)

    cell_hub_nbrs = [[h for h in adj[u] if dist[h] == 1] for u in cells]
    hub_target_nbrs = {h: [t for t in adj[h] if dist[t] == 0] for h in hubs}

    checked = 0
    for assignment in product(*cell_hub_nbrs):
        checked += 1
        inflow = {h: 0 for h in hubs}
        for h in assignment:
            inflow[h] += 1
        if any(val % 2 != 0 for val in inflow.values()):
            continue

        # Each active hub h sends inflow[h] // 2 integral pebbles to its target(s)
        active = [(h, val // 2) for h, val in inflow.items() if val > 0]
        need = {t: demand[t] - C[t] for t in targets}

        def match_targets(idx):
            if idx == len(active):
                return all(need[t] == 0 for t in targets)
            h, k = active[idx]
            for choice in product(hub_target_nbrs[h], repeat=k):
                for t in choice:
                    need[t] -= 1
                if all(need[t] >= 0 for t in targets) and match_targets(idx + 1):
                    return True
                for t in choice:
                    need[t] += 1
            return False

        assert not match_targets(0), f"Unexpected IP solution found: {assignment}"

    return phi_C, checked


def highs_crosscheck(n, edges, C, demand, integral=True):
    """Independent SciPy HiGHS check with presolve=False."""
    m = len(edges)
    rows, cols, data = [], [], []
    for j, (u, v) in enumerate(edges):
        rows.extend([u, v, v, u])
        cols.extend([2 * j, 2 * j, 2 * j + 1, 2 * j + 1])
        data.extend([-2.0, 1.0, -2.0, 1.0])
    A = csc_matrix((data, (rows, cols)), shape=(n, 2 * m))
    rhs = np.array([demand.get(v, 0) - C[v] for v in range(n)], dtype=float)
    res = milp(
        c=np.ones(2 * m, dtype=float),
        integrality=np.ones(2 * m, dtype=int) if integral else np.zeros(2 * m, dtype=int),
        bounds=Bounds(0, np.inf),
        constraints=LinearConstraint(A, rhs, np.inf),
        options={"presolve": False},
    )
    return int(res.status), (None if res.fun is None else round(float(res.fun), 6))


INSTANCES = [
    {
        "name": "n=15 Minimal Counterexample (M0, M1 edge-disjoint 6-cycle)",
        "n": 15,
        "C": [0, 0, 0,  0, 0, 0,  0, 0, 0,  2, 2, 2, 2, 2, 2],
        "edges": [
            (0, 3), (2, 3), (0, 4), (2, 4), (0, 5), (2, 5),
            (1, 6), (1, 7), (1, 8),
            (3, 9), (3, 10), (4, 11), (4, 12), (5, 13), (5, 14),
            (6, 9), (6, 11), (7, 10), (7, 13), (8, 12), (8, 14),
        ],
        "lifts": {
            0: [(9, 3), (10, 3), (3, 0), (11, 4), (12, 4), (4, 0), (13, 5), (14, 5), (5, 0)],
            1: [(9, 6), (11, 6), (6, 1), (10, 7), (13, 7), (7, 1), (12, 8), (14, 8), (8, 1)],
            2: [(9, 3), (10, 3), (3, 2), (11, 4), (12, 4), (4, 2), (13, 5), (14, 5), (5, 2)],
        },
    },
    {
        "name": "n=18 Strictly Private-Hub Counterexample (rainbow-free M0, M1, M2)",
        "n": 18,
        "C": [0, 0, 0,  0, 0, 0,  0, 0, 0,  0, 0, 0,  2, 2, 2, 2, 2, 2],
        "edges": [
            (0, 3), (0, 4), (0, 5),
            (1, 6), (1, 7), (1, 8),
            (2, 9), (2, 10), (2, 11),
            (3, 12), (3, 13), (4, 14), (4, 15), (5, 16), (5, 17),
            (6, 12), (6, 14), (7, 13), (7, 16), (8, 15), (8, 17),
            (9, 12), (9, 15), (10, 13), (10, 14), (11, 16), (11, 17),
        ],
        "lifts": {
            0: [(12, 3), (13, 3), (3, 0), (14, 4), (15, 4), (4, 0), (16, 5), (17, 5), (5, 0)],
            1: [(12, 6), (14, 6), (6, 1), (13, 7), (16, 7), (7, 1), (15, 8), (17, 8), (8, 1)],
            2: [(12, 9), (15, 9), (9, 2), (13, 10), (14, 10), (10, 2), (16, 11), (17, 11), (11, 2)],
        },
    },
]


def main():
    D = {0: 1, 1: 1, 2: 1}
    for inst in INSTANCES:
        n, edges, C, lifts = inst["n"], inst["edges"], inst["C"], inst["lifts"]
        print("=" * 72)
        print(f"INSTANCE: {inst['name']}")
        print(f"  n = {n}, |E| = {len(edges)}, sum(C) = {sum(C)}")

        # (A) Verify all 3 unassisted sequential lifts (and hence assisted lifts C_r)
        for r in (0, 1, 2):
            check_sequential_pebbling(edges, C, {r: 3}, lifts[r])
            Cr = list(C)
            for o in (0, 1, 2):
                if o != r:
                    Cr[o] += 1
            check_sequential_pebbling(edges, Cr, {r: 3}, lifts[r])
        print("  [PASS] All 3 unassisted & assisted lifts (3e_0, 3e_1, 3e_2) verified sequentially.")

        # (B) Verify LP_D feasibility in exact rational arithmetic
        lp_cost = check_exact_lp_witness(n, C, D, [lifts[0], lifts[1], lifts[2]])
        print(f"  [PASS] Exact rational LP_D is FEASIBLE (cost = {lp_cost}).")

        # (C) Prove IP_D infeasibility via tight potential + exact integer exhaustion
        phi, states = prove_ip_infeasible_exact(n, edges, C, D)
        print(f"  [PASS] Exact pure-integer IP_D is INFEASIBLE (Phi_T = {phi}, exhausted {states} zero-loss states).")

        # (D) Optional HiGHS cross-check
        if HAS_SCIPY:
            ip_st, _ = highs_crosscheck(n, edges, C, D, integral=True)
            lp_st, lp_obj = highs_crosscheck(n, edges, C, D, integral=False)
            assert ip_st == 2 and lp_st == 0 and abs(lp_obj - float(lp_cost)) < 1e-6
            print(f"  [PASS] SciPy HiGHS (presolve=False) confirms IP status={ip_st} (infeasible), LP obj={lp_obj}.")

        print("  ==> DISPROOF CONFIRMED.")


if __name__ == "__main__":
    main()
