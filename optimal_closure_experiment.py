#!/usr/bin/env python3
"""Deterministic verification and scalability study for optimal-closure hysteresis.

The implementation deliberately uses only the Python standard library.  It
checks the lattice-policy claims by exhaustive enumeration on small DAGs,
stress-tests both extreme minimum-cut conventions under exact ties, implements
both the original successive-envelope construction and the single-envelope
algorithm implied by monotone composition, and benchmarks exact maximum
closure on synthetic and public-source dependency DAGs.
"""

from __future__ import annotations

import ast
from collections import deque
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
import math
import platform
import random
import statistics
import sys
import sysconfig
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "optimal_closure_results.json"
PUBLIC_GRAPH = ROOT / "cpython_stdlib_import_dag.json"

# Dinic's blocking-flow DFS can follow a long prerequisite chain.
sys.setrecursionlimit(max(100_000, sys.getrecursionlimit()))


def random_prerequisites(n: int, rng: random.Random, max_parents: int = 3) -> list[set[int]]:
    parents = [set() for _ in range(n)]
    for k in range(1, n):
        if rng.random() < 0.78:
            count = rng.randint(1, min(max_parents, k))
            parents[k].update(rng.sample(range(k), count))
    return parents


def ancestor_masks(parents: list[set[int]]) -> list[int]:
    masks: list[int] = []
    for k, ps in enumerate(parents):
        mask = 0
        for p in ps:
            mask |= 1 << p
            mask |= masks[p]
        masks.append(mask)
    return masks


def close_mask(mask: int, ancestors: list[int]) -> int:
    changed = True
    while changed:
        changed = False
        for k, anc in enumerate(ancestors):
            if mask & (1 << k):
                new_mask = mask | anc
                if new_mask != mask:
                    mask = new_mask
                    changed = True
    return mask


def closed_masks(n: int, ancestors: list[int]) -> list[int]:
    return [m for m in range(1 << n) if close_mask(m, ancestors) == m]


def weight_vector(alpha, eta, cplus, cminus, y: int, s: float) -> list[float]:
    return [
        alpha[k] - eta[k] * s - cplus[k]
        + (cplus[k] + cminus[k]) * ((y >> k) & 1)
        for k in range(len(alpha))
    ]


def value(mask: int, weights: list[float]) -> float:
    return sum(w for k, w in enumerate(weights) if mask & (1 << k))


def extreme_optima(feasible: list[int], weights: list[float], tol: float = 1e-9) -> tuple[int, int, float]:
    vals = [(value(m, weights), m) for m in feasible]
    best = max(v for v, _ in vals)
    opts = [m for v, m in vals if abs(v - best) <= tol]
    least = opts[0]
    greatest = opts[0]
    for m in opts[1:]:
        least &= m
        greatest |= m
    return least, greatest, best


def exhaustive_verification(instances: int = 40, n: int = 7) -> dict:
    checks = {
        "instances": instances,
        "states": 0,
        "state_pairs": 0,
        "pressure_comparisons": 0,
        "ordered_input_comparisons": 0,
        "sampling_invariance_checks": 0,
        "idempotence_checks": 0,
        "mincut_extreme_checks": 0,
        "violations": 0,
    }
    for seed in range(instances):
        rng = random.Random(910_000 + seed)
        parents = random_prerequisites(n, rng, max_parents=2)
        ancestors = ancestor_masks(parents)
        feasible = closed_masks(n, ancestors)
        alpha = [rng.uniform(1.0, 8.0) for _ in range(n)]
        eta = [rng.uniform(0.3, 1.4) for _ in range(n)]
        cplus = [rng.uniform(0.1, 1.8) for _ in range(n)]
        cminus = [rng.uniform(0.1, 1.8) for _ in range(n)]
        pressures = [0.35, 1.4, 2.8, 4.6, 6.9, 9.2]
        maps: dict[tuple[int, float], tuple[int, int]] = {}
        for y in feasible:
            for s in pressures:
                weights = weight_vector(alpha, eta, cplus, cminus, y, s)
                least, greatest, best = extreme_optima(
                    feasible, weights
                )
                maps[(y, s)] = (least, greatest)
                checks["states"] += 1
                cut_least, cut_greatest, cut_value = maximum_closure_extremes(
                    weights, parents
                )
                least_mask = sum(1 << k for k in cut_least)
                greatest_mask = sum(1 << k for k in cut_greatest)
                checks["mincut_extreme_checks"] += 2
                if (
                    abs(cut_value - best) > 1e-8
                    or least_mask != least
                    or greatest_mask != greatest
                ):
                    checks["violations"] += 1

        # Isotonicity in the incumbent portfolio.
        for y in feasible:
            for z in feasible:
                if y & ~z:
                    continue
                checks["state_pairs"] += 1
                for s in pressures:
                    ly, gy = maps[(y, s)]
                    lz, gz = maps[(z, s)]
                    if (ly & ~lz) or (gy & ~gz):
                        checks["violations"] += 1
                for s_high in pressures:
                    for s_low in pressures:
                        if s_high < s_low:
                            continue
                        ly, gy = maps[(y, s_high)]
                        lz, gz = maps[(z, s_low)]
                        checks["ordered_input_comparisons"] += 2
                        if (ly & ~lz) or (gy & ~gz):
                            checks["violations"] += 1

        # Antitonicity in pressure and idempotence of both extreme selectors.
        for y in feasible:
            for i, s1 in enumerate(pressures):
                l1, g1 = maps[(y, s1)]
                wl = weight_vector(alpha, eta, cplus, cminus, l1, s1)
                wg = weight_vector(alpha, eta, cplus, cminus, g1, s1)
                ll, _, _ = extreme_optima(feasible, wl)
                _, gg, _ = extreme_optima(feasible, wg)
                checks["idempotence_checks"] += 2
                if ll != l1 or gg != g1:
                    checks["violations"] += 1
                for s2 in pressures[i + 1 :]:
                    l2, g2 = maps[(y, s2)]
                    checks["pressure_comparisons"] += 1
                    if (l2 & ~l1) or (g2 & ~g1):
                        checks["violations"] += 1

        # Monotone composition from every grid-stable starting state.
        for y in feasible:
            for selector_index in (0, 1):
                for i, s0 in enumerate(pressures):
                    if maps[(y, s0)][selector_index] != y:
                        continue
                    for j in range(i, len(pressures)):
                        r = pressures[j]
                        intermediate = maps[(y, r)][selector_index]
                        for t in pressures[j:]:
                            composed = maps[(intermediate, t)][selector_index]
                            direct = maps[(y, t)][selector_index]
                            checks["sampling_invariance_checks"] += 1
                            if composed != direct:
                                checks["violations"] += 1
                    for j in range(i, -1, -1):
                        r = pressures[j]
                        intermediate = maps[(y, r)][selector_index]
                        for t in reversed(pressures[: j + 1]):
                            composed = maps[(intermediate, t)][selector_index]
                            direct = maps[(y, t)][selector_index]
                            checks["sampling_invariance_checks"] += 1
                            if composed != direct:
                                checks["violations"] += 1
    return checks


def tie_stress_verification(instances: int = 40, n: int = 7) -> dict:
    """Exercise least/greatest cut conventions on integer-valued tie cases."""
    checks = {
        "instances": instances,
        "optimization_cases": 0,
        "nonunique_cases": 0,
        "mincut_extreme_checks": 0,
        "idempotence_checks": 0,
        "violations": 0,
    }
    pressures = [0, 1, 2, 3, 4, 5]
    for seed in range(instances):
        rng = random.Random(1_210_000 + seed)
        parents = random_prerequisites(n, rng, max_parents=2)
        ancestors = ancestor_masks(parents)
        feasible = closed_masks(n, ancestors)
        alpha = [rng.randint(0, 7) for _ in range(n)]
        eta = [rng.randint(1, 3) for _ in range(n)]
        cplus = [rng.randint(0, 3) for _ in range(n)]
        cminus = [rng.randint(0, 3) for _ in range(n)]
        for y in feasible:
            for s in pressures:
                weights = weight_vector(alpha, eta, cplus, cminus, y, s)
                least, greatest, best = extreme_optima(feasible, weights, tol=0.0)
                cut_least, cut_greatest, cut_value = maximum_closure_extremes(
                    weights, parents
                )
                least_mask = sum(1 << k for k in cut_least)
                greatest_mask = sum(1 << k for k in cut_greatest)
                checks["optimization_cases"] += 1
                checks["mincut_extreme_checks"] += 2
                if least != greatest:
                    checks["nonunique_cases"] += 1
                if (
                    cut_value != best
                    or least_mask != least
                    or greatest_mask != greatest
                ):
                    checks["violations"] += 1

                wl = weight_vector(alpha, eta, cplus, cminus, least, s)
                wg = weight_vector(alpha, eta, cplus, cminus, greatest, s)
                ll = extreme_optima(feasible, wl, tol=0.0)[0]
                gg = extreme_optima(feasible, wg, tol=0.0)[1]
                checks["idempotence_checks"] += 2
                if ll != least or gg != greatest:
                    checks["violations"] += 1
    return checks


@dataclass
class Edge:
    to: int
    rev: int
    cap: float


class Dinic:
    def __init__(self, n: int):
        self.g: list[list[Edge]] = [[] for _ in range(n)]

    def add_edge(self, u: int, v: int, cap: float) -> None:
        fwd = Edge(v, len(self.g[v]), cap)
        rev = Edge(u, len(self.g[u]), 0.0)
        self.g[u].append(fwd)
        self.g[v].append(rev)

    def max_flow(self, source: int, sink: int) -> float:
        flow = 0.0
        n = len(self.g)
        while True:
            level = [-1] * n
            level[source] = 0
            q = deque([source])
            while q:
                u = q.popleft()
                for e in self.g[u]:
                    if e.cap > 1e-12 and level[e.to] < 0:
                        level[e.to] = level[u] + 1
                        q.append(e.to)
            if level[sink] < 0:
                return flow
            it = [0] * n

            def dfs(u: int, pushed: float) -> float:
                if u == sink:
                    return pushed
                while it[u] < len(self.g[u]):
                    e = self.g[u][it[u]]
                    if e.cap > 1e-12 and level[e.to] == level[u] + 1:
                        got = dfs(e.to, min(pushed, e.cap))
                        if got > 1e-12:
                            e.cap -= got
                            self.g[e.to][e.rev].cap += got
                            return got
                    it[u] += 1
                return 0.0

            while True:
                pushed = dfs(source, math.inf)
                if pushed <= 1e-12:
                    break
                flow += pushed

    def reachable(self, source: int) -> list[bool]:
        seen = [False] * len(self.g)
        seen[source] = True
        q = deque([source])
        while q:
            u = q.popleft()
            for e in self.g[u]:
                if e.cap > 1e-10 and not seen[e.to]:
                    seen[e.to] = True
                    q.append(e.to)
        return seen

    def can_reach(self, sink: int) -> list[bool]:
        """Return vertices with a positive-residual-capacity path to sink."""
        reverse_residual = [[] for _ in self.g]
        for u, edges in enumerate(self.g):
            for edge in edges:
                if edge.cap > 1e-10:
                    reverse_residual[edge.to].append(u)
        seen = [False] * len(self.g)
        seen[sink] = True
        q = deque([sink])
        while q:
            v = q.popleft()
            for u in reverse_residual[v]:
                if not seen[u]:
                    seen[u] = True
                    q.append(u)
        return seen


def maximum_closure_extremes(
    weights: list[float], parents: list[set[int]]
) -> tuple[set[int], set[int], float]:
    n = len(weights)
    source, sink = n, n + 1
    net = Dinic(n + 2)
    inf_cap = 1.0 + sum(abs(w) for w in weights)
    for k, w in enumerate(weights):
        if w > 0:
            net.add_edge(source, k, w)
        elif w < 0:
            net.add_edge(k, sink, -w)
        for p in parents[k]:
            net.add_edge(k, p, inf_cap)
    net.max_flow(source, sink)
    source_reach = net.reachable(source)
    sink_reachable = net.can_reach(sink)
    least = {k for k in range(n) if source_reach[k]}
    greatest = {k for k in range(n) if not sink_reachable[k]}
    least_value = sum(weights[k] for k in least)
    greatest_value = sum(weights[k] for k in greatest)
    if abs(least_value - greatest_value) > 1e-8:
        raise AssertionError("extreme minimum cuts have different values")
    return least, greatest, least_value


def maximum_closure(weights: list[float], parents: list[set[int]]) -> tuple[set[int], float]:
    least, _, optimum = maximum_closure_extremes(weights, parents)
    return least, optimum


def ancestor_sets(parents: list[set[int]]) -> list[set[int]]:
    ans: list[set[int]] = []
    for k, ps in enumerate(parents):
        cur = set(ps)
        for p in ps:
            cur.update(ans[p])
        ans.append(cur)
    return ans


def repaired_sign_sets(weights: list[float], ancestors: list[set[int]]) -> tuple[set[int], set[int], bool]:
    pos = {k for k, w in enumerate(weights) if w > 0}
    add_repair = set(pos)
    for k in list(pos):
        add_repair.update(ancestors[k])
    prune_repair = {k for k in pos if ancestors[k].issubset(pos)}
    raw_feasible = all(ancestors[k].issubset(pos) for k in pos)
    return add_repair, prune_repair, raw_feasible


def mask_sum(mask: int, values: list[float]) -> float:
    return sum(v for k, v in enumerate(values) if mask & (1 << k))


def fraction_mask_sum(mask: int, values: list[Fraction]) -> Fraction:
    """Exact counterpart of ``mask_sum`` for rational certificates."""
    return sum(
        (v for k, v in enumerate(values) if mask & (1 << k)),
        Fraction(0),
    )


def rational_weight_vector(
    alpha: list[Fraction],
    eta: list[Fraction],
    cplus: list[Fraction],
    cminus: list[Fraction],
    y: int,
    s: Fraction,
) -> list[Fraction]:
    return [
        alpha[k] - eta[k] * s - cplus[k]
        + (cplus[k] + cminus[k]) * ((y >> k) & 1)
        for k in range(len(alpha))
    ]


def fixed_incumbent_envelope(
    intercept: list[float],
    eta: list[float],
    parents: list[set[int]],
    low: float,
    high: float,
    selector: str = "least",
) -> dict:
    """Enumerate a canonical parametric-closure envelope by min-cut recursion.

    The returned transitions are ordered from low to high pressure.  Each entry
    has the larger low-pressure closure in ``from`` and the smaller
    high-pressure closure in ``to``.  The algorithm queries a static min cut at
    intersections of endpoint objective lines; if a third canonical state is
    optimal there, it recurses on the two subintervals.
    """
    if selector not in {"least", "greatest"}:
        raise ValueError("selector must be 'least' or 'greatest'")
    if not low < high:
        raise ValueError("low must be smaller than high")

    calls = 0
    cache: dict[str, int] = {}

    def solve(s: float) -> int:
        nonlocal calls
        key = float(s).hex()
        if key in cache:
            return cache[key]
        weights = [a - e * s for a, e in zip(intercept, eta)]
        least, greatest, _ = maximum_closure_extremes(weights, parents)
        calls += 1
        chosen = least if selector == "least" else greatest
        state = sum(1 << k for k in chosen)
        cache[key] = state
        return state

    low_state = solve(low)
    high_state = solve(high)
    events: list[dict] = []

    def recurse(a: float, state_a: int, b: float, state_b: int) -> None:
        if state_a == state_b:
            return
        if state_b & ~state_a:
            raise AssertionError("parametric closure is not nested")
        slope_gap = mask_sum(state_a, eta) - mask_sum(state_b, eta)
        if slope_gap <= 0:
            raise AssertionError("distinct nested states must have positive slope gap")
        crossing = (
            mask_sum(state_a, intercept) - mask_sum(state_b, intercept)
        ) / slope_gap
        if crossing < a - 1e-8 or crossing > b + 1e-8:
            raise AssertionError("endpoint-line intersection left its interval")
        crossing = min(max(crossing, a), b)
        middle = solve(crossing)
        if middle == state_a or middle == state_b:
            events.append({"s": crossing, "from": state_a, "to": state_b})
            return
        recurse(a, state_a, crossing, middle)
        recurse(crossing, middle, b, state_b)

    recurse(low, low_state, high, high_state)
    events.sort(key=lambda row: row["s"])
    return {
        "low_state": low_state,
        "high_state": high_state,
        "events": events,
        "mincut_calls": calls,
    }


def envelope_state(envelope: dict, pressure: float) -> int:
    """Return the one-sided state away from exact breakpoint ties."""
    state = envelope["low_state"]
    for event in envelope["events"]:
        if pressure > event["s"] + 1e-9:
            state = event["to"]
    return state


def breakpoint_envelope_verification(instances: int = 30, n: int = 8) -> dict:
    checks = {
        "instances": instances,
        "envelopes": 0,
        "events": 0,
        "mincut_calls": 0,
        "off_breakpoint_comparisons": 0,
        "violations": 0,
    }
    for seed in range(instances):
        rng = random.Random(1_510_000 + seed)
        parents = random_prerequisites(n, rng, max_parents=2)
        ancestors = ancestor_masks(parents)
        feasible = closed_masks(n, ancestors)
        alpha = [rng.uniform(1.0, 9.0) for _ in range(n)]
        eta = [rng.uniform(0.2, 1.5) for _ in range(n)]
        cplus = [rng.uniform(0.1, 2.0) for _ in range(n)]
        cminus = [rng.uniform(0.1, 2.0) for _ in range(n)]
        y = rng.choice(feasible)
        intercept = [
            alpha[k] - cplus[k]
            + (cplus[k] + cminus[k]) * ((y >> k) & 1)
            for k in range(n)
        ]
        for selector in ("least", "greatest"):
            envelope = fixed_incumbent_envelope(
                intercept, eta, parents, 0.0, 10.0, selector
            )
            checks["envelopes"] += 1
            checks["events"] += len(envelope["events"])
            checks["mincut_calls"] += envelope["mincut_calls"]
            breakpoints = [event["s"] for event in envelope["events"]]
            for j in range(101):
                s = (j + 0.37) * 10.0 / 101.0
                if any(abs(s - point) < 1e-7 for point in breakpoints):
                    continue
                weights = [a - e * s for a, e in zip(intercept, eta)]
                least, greatest, _ = extreme_optima(feasible, weights)
                exact = least if selector == "least" else greatest
                checks["off_breakpoint_comparisons"] += 1
                if envelope_state(envelope, s) != exact:
                    checks["violations"] += 1
    return checks


def successive_envelope_path(
    alpha: list[float],
    eta: list[float],
    cplus: list[float],
    cminus: list[float],
    parents: list[set[int]],
    start_state: int,
    start_pressure: float,
    end_pressure: float,
    selector: str = "least",
) -> dict:
    """Legacy construction: rebuild a fixed-incumbent envelope after each event."""
    direction = "increasing" if end_pressure > start_pressure else "decreasing"
    ancestors = ancestor_masks(parents)
    state = close_mask(start_state, ancestors)
    current = start_pressure
    events: list[dict] = []
    mincut_calls = 0
    envelope_calls = 0
    n = len(alpha)
    for _ in range(n + 1):
        intercept = [
            alpha[k] - cplus[k]
            + (cplus[k] + cminus[k]) * ((state >> k) & 1)
            for k in range(n)
        ]
        low, high = sorted((current, end_pressure))
        if high - low <= 1e-12:
            break
        envelope = fixed_incumbent_envelope(
            intercept, eta, parents, low, high, selector
        )
        envelope_calls += 1
        mincut_calls += envelope["mincut_calls"]
        if direction == "increasing":
            candidates = [e for e in envelope["events"] if e["s"] > current + 1e-9]
            if not candidates:
                break
            event = min(candidates, key=lambda row: row["s"])
            new_state = event["to"]
            next_current = math.nextafter(event["s"], math.inf)
        else:
            candidates = [e for e in envelope["events"] if e["s"] < current - 1e-9]
            if not candidates:
                break
            event = max(candidates, key=lambda row: row["s"])
            new_state = event["from"]
            next_current = math.nextafter(event["s"], -math.inf)
        if new_state == state:
            raise AssertionError("event did not change the endogenous state")
        events.append({"s": event["s"], "from": state, "to": new_state})
        state = new_state
        current = next_current
    else:
        raise AssertionError("more than n strict events on one monotone leg")
    return {
        "events": events,
        "envelope_calls": envelope_calls,
        "mincut_calls": mincut_calls,
    }


def event_driven_path(
    alpha: list[float],
    eta: list[float],
    cplus: list[float],
    cminus: list[float],
    parents: list[set[int]],
    start_state: int,
    start_pressure: float,
    end_pressure: float,
    selector: str = "least",
) -> dict:
    """Trace a monotone leg with one fixed-initial-incumbent envelope.

    Monotone composition gives H_t(H_r(y0)) = H_t(y0).  Hence the entire
    endogenous path is the canonical parametric closure envelope built once
    from the stable initial state y0.  The legacy successive construction is
    retained above only as an equivalence and performance baseline.
    """
    if selector not in {"least", "greatest"}:
        raise ValueError("selector must be 'least' or 'greatest'")
    if start_pressure == end_pressure:
        return {"events": [], "envelope_calls": 0, "mincut_calls": 0}

    direction = "increasing" if end_pressure > start_pressure else "decreasing"
    ancestors = ancestor_masks(parents)
    initial = close_mask(start_state, ancestors)
    initial_weights = weight_vector(
        alpha, eta, cplus, cminus, initial, start_pressure
    )
    least, greatest, _ = maximum_closure_extremes(initial_weights, parents)
    stable = least if selector == "least" else greatest
    stable_mask = sum(1 << k for k in stable)
    if stable_mask != initial:
        raise ValueError("single-envelope path requires a selector-stable start state")

    intercept = [
        alpha[k] - cplus[k]
        + (cplus[k] + cminus[k]) * ((initial >> k) & 1)
        for k in range(len(alpha))
    ]
    low, high = sorted((start_pressure, end_pressure))
    envelope = fixed_incumbent_envelope(
        intercept, eta, parents, low, high, selector
    )

    if direction == "increasing":
        events = [
            {"s": row["s"], "from": row["from"], "to": row["to"]}
            for row in envelope["events"]
            if start_pressure - 1e-9 <= row["s"] <= end_pressure + 1e-9
        ]
    else:
        events = [
            {"s": row["s"], "from": row["to"], "to": row["from"]}
            for row in reversed(envelope["events"])
            if end_pressure - 1e-9 <= row["s"] <= start_pressure + 1e-9
        ]

    current = initial
    for row in events:
        if row["from"] != current:
            raise AssertionError("single-envelope events do not form a state path")
        current = row["to"]
    if len(events) > len(alpha):
        raise AssertionError("more than n strict events on one monotone leg")
    return {
        "events": events,
        "envelope_calls": 1,
        "mincut_calls": envelope["mincut_calls"],
    }


def single_envelope_equivalence_verification(instances: int = 30, n: int = 10) -> dict:
    """Compare one-envelope paths with the legacy construction and direct updates."""
    checks = {
        "instances": instances,
        "legs": 0,
        "event_sequences": 0,
        "direct_state_checks": 0,
        "violations": 0,
    }
    probe_pressures = [0.0, 0.37, 1.2, 2.75, 4.4, 6.05, 8.3, 10.0]
    for seed in range(instances):
        rng = random.Random(1_710_000 + seed)
        parents = random_prerequisites(n, rng, max_parents=2)
        alpha = [rng.uniform(1.0, 9.0) for _ in range(n)]
        eta = [rng.uniform(0.2, 1.5) for _ in range(n)]
        cplus = [rng.uniform(0.1, 2.0) for _ in range(n)]
        cminus = [rng.uniform(0.1, 2.0) for _ in range(n)]

        def stable_state(seed_state: int, pressure: float, selector: str) -> int:
            weights = weight_vector(
                alpha, eta, cplus, cminus, seed_state, pressure
            )
            least, greatest, _ = maximum_closure_extremes(weights, parents)
            chosen = least if selector == "least" else greatest
            return sum(1 << k for k in chosen)

        for selector in ("least", "greatest"):
            for direction in ("increasing", "decreasing"):
                start_pressure, end_pressure, seed_state = (
                    (0.0, 10.0, (1 << n) - 1)
                    if direction == "increasing"
                    else (10.0, 0.0, 0)
                )
                start = stable_state(seed_state, start_pressure, selector)
                single = event_driven_path(
                    alpha, eta, cplus, cminus, parents, start,
                    start_pressure, end_pressure, selector
                )
                legacy = successive_envelope_path(
                    alpha, eta, cplus, cminus, parents, start,
                    start_pressure, end_pressure, selector
                )
                checks["legs"] += 1
                checks["event_sequences"] += 1
                same_events = len(single["events"]) == len(legacy["events"])
                if same_events:
                    same_events = all(
                        a["from"] == b["from"]
                        and a["to"] == b["to"]
                        and abs(a["s"] - b["s"]) <= 1e-8
                        for a, b in zip(single["events"], legacy["events"])
                    )
                if not same_events:
                    checks["violations"] += 1

                ordered_probes = (
                    probe_pressures
                    if direction == "increasing"
                    else list(reversed(probe_pressures))
                )
                state = start
                for pressure in ordered_probes:
                    if (
                        direction == "increasing" and pressure < start_pressure
                    ) or (
                        direction == "decreasing" and pressure > start_pressure
                    ):
                        continue
                    direct = stable_state(start, pressure, selector)
                    step = stable_state(state, pressure, selector)
                    checks["direct_state_checks"] += 1
                    if direct != step:
                        checks["violations"] += 1
                    state = step
    return checks


def event_path_benchmark() -> dict:
    """Compare the one-envelope algorithm, its legacy ablation, and grids."""
    sizes = [50, 100, 250]
    spacings = [0.5, 0.1, 0.02]
    rows = []
    grid = {
        str(spacing): {
            "spacing": spacing,
            "legs": 0,
            "exact_events": 0,
            "observed_transitions": 0,
            "merged_or_missed_events": 0,
            "grid_mincut_calls": 0,
            "sampling_state_checks": 0,
            "sampling_state_mismatches": 0,
            "endpoint_mismatches": 0,
            "max_event_localization_error": 0.0,
            "runtime_ms": 0.0,
        }
        for spacing in spacings
    }

    for n in sizes:
        event_counts = []
        single_envelope_counts = []
        single_cut_counts = []
        single_runtimes = []
        legacy_envelope_counts = []
        legacy_cut_counts = []
        legacy_runtimes = []
        speedups = []
        cut_reductions = []
        single_bound_ratios = []
        event_mismatches = 0
        for replicate in range(3):
            rng = random.Random(1_810_000 + 1000 * n + replicate)
            parents = random_prerequisites(n, rng)
            ancestors = ancestor_masks(parents)
            alpha = [rng.uniform(1.0, 10.0) for _ in range(n)]
            eta = [rng.uniform(0.25, 1.25) for _ in range(n)]
            cplus = [rng.uniform(0.1, 2.2) for _ in range(n)]
            cminus = [rng.uniform(0.1, 2.2) for _ in range(n)]

            def least_state(incumbent: int, pressure: float) -> int:
                weights = weight_vector(
                    alpha, eta, cplus, cminus, incumbent, pressure
                )
                least, _, _ = maximum_closure_extremes(weights, parents)
                return sum(1 << k for k in least)

            starts = {
                "increasing": least_state((1 << n) - 1, 0.0),
                "decreasing": least_state(0, 10.0),
            }
            for direction in ("increasing", "decreasing"):
                start_pressure, end_pressure = (
                    (0.0, 10.0) if direction == "increasing" else (10.0, 0.0)
                )
                start_state = starts[direction]
                t0 = time.perf_counter()
                single = event_driven_path(
                    alpha,
                    eta,
                    cplus,
                    cminus,
                    parents,
                    start_state,
                    start_pressure,
                    end_pressure,
                    "least",
                )
                single_runtime_ms = (time.perf_counter() - t0) * 1000.0
                t0 = time.perf_counter()
                legacy = successive_envelope_path(
                    alpha,
                    eta,
                    cplus,
                    cminus,
                    parents,
                    start_state,
                    start_pressure,
                    end_pressure,
                    "least",
                )
                legacy_runtime_ms = (time.perf_counter() - t0) * 1000.0
                exact_events = len(single["events"])
                terminal_state = (
                    single["events"][-1]["to"]
                    if single["events"] else start_state
                )
                if len(legacy["events"]) != exact_events:
                    event_mismatches += 1
                else:
                    for a, b in zip(single["events"], legacy["events"]):
                        if (
                            a["from"] != b["from"]
                            or a["to"] != b["to"]
                            or abs(a["s"] - b["s"]) > 1e-8
                        ):
                            event_mismatches += 1
                            break
                event_counts.append(exact_events)
                single_envelope_counts.append(single["envelope_calls"])
                single_cut_counts.append(single["mincut_calls"])
                single_runtimes.append(single_runtime_ms)
                legacy_envelope_counts.append(legacy["envelope_calls"])
                legacy_cut_counts.append(legacy["mincut_calls"])
                legacy_runtimes.append(legacy_runtime_ms)
                speedups.append(legacy_runtime_ms / max(single_runtime_ms, 1e-12))
                cut_reductions.append(
                    100.0 * (legacy["mincut_calls"] - single["mincut_calls"])
                    / max(legacy["mincut_calls"], 1)
                )
                single_bound = 2 * n + 1
                single_bound_ratios.append(single["mincut_calls"] / single_bound)

                for spacing in spacings:
                    record = grid[str(spacing)]
                    steps = int(round(10.0 / spacing))
                    pressures = [spacing * j for j in range(steps + 1)]
                    if direction == "decreasing":
                        pressures.reverse()
                    state = start_state
                    observed = 0
                    for pressure in pressures:
                        t_grid = time.perf_counter()
                        next_state = least_state(state, pressure)
                        record["runtime_ms"] += (
                            time.perf_counter() - t_grid
                        ) * 1000.0
                        direct_state = least_state(start_state, pressure)
                        record["sampling_state_checks"] += 1
                        if next_state != direct_state:
                            record["sampling_state_mismatches"] += 1
                        if next_state != state:
                            observed += 1
                            state = next_state
                    record["legs"] += 1
                    record["exact_events"] += exact_events
                    record["observed_transitions"] += observed
                    record["merged_or_missed_events"] += max(
                        0, exact_events - observed
                    )
                    record["grid_mincut_calls"] += len(pressures)
                    if state != terminal_state:
                        record["endpoint_mismatches"] += 1
                    for event in single["events"]:
                        event_s = event["s"]
                        if direction == "increasing":
                            detected = spacing * math.ceil(
                                (event_s - 1e-12) / spacing
                            )
                            lag = max(0.0, detected - event_s)
                        else:
                            detected = spacing * math.floor(
                                (event_s - 1e-12) / spacing
                            )
                            lag = max(0.0, event_s - detected)
                        record["max_event_localization_error"] = max(
                            record["max_event_localization_error"], lag
                        )

        rows.append(
            {
                "n": n,
                "legs": len(event_counts),
                "mean_events": statistics.mean(event_counts),
                "single_mean_envelope_calls": statistics.mean(single_envelope_counts),
                "single_mean_mincut_calls": statistics.mean(single_cut_counts),
                "single_median_runtime_ms": statistics.median(single_runtimes),
                "legacy_mean_envelope_calls": statistics.mean(legacy_envelope_counts),
                "legacy_mean_mincut_calls": statistics.mean(legacy_cut_counts),
                "legacy_median_runtime_ms": statistics.median(legacy_runtimes),
                "median_speedup_x": statistics.median(speedups),
                "mean_cut_reduction_pct": statistics.mean(cut_reductions),
                "max_single_bound_ratio": max(single_bound_ratios),
                "event_sequence_mismatches": event_mismatches,
            }
        )
    return {"event_driven": rows, "uniform_grid": list(grid.values())}


def scalability_experiment() -> list[dict]:
    sizes = [50, 100, 250, 500, 1000, 2500, 5000, 10000]
    pressure_grid = [0.5 * i for i in range(21)]
    rows = []
    for n in sizes:
        instances = 5 if n <= 1000 else 3
        runtimes = []
        infeasible = 0
        solved = 0
        heuristic_optimal = 0
        gaps = []
        distinct_counts = []
        for seed in range(instances):
            rng = random.Random(730_000 + 1000 * n + seed)
            parents = random_prerequisites(n, rng)
            ancestors = ancestor_sets(parents)
            alpha = [rng.uniform(1.0, 10.0) for _ in range(n)]
            eta = [rng.uniform(0.25, 1.25) for _ in range(n)]
            cplus = [rng.uniform(0.1, 2.2) for _ in range(n)]
            cminus = [rng.uniform(0.1, 2.2) for _ in range(n)]
            raw_y = {k for k in range(n) if rng.random() < 0.22}
            y = set(raw_y)
            for k in list(raw_y):
                y.update(ancestors[k])
            states = set()
            for s in pressure_grid:
                weights = [
                    alpha[k] - eta[k] * s - cplus[k]
                    + (cplus[k] + cminus[k]) * (1 if k in y else 0)
                    for k in range(n)
                ]
                t0 = time.perf_counter()
                exact, exact_value = maximum_closure(weights, parents)
                runtimes.append((time.perf_counter() - t0) * 1000.0)
                states.add(tuple(sorted(exact)))
                add_repair, prune_repair, raw_feasible = repaired_sign_sets(weights, ancestors)
                infeasible += 0 if raw_feasible else 1
                solved += 1
                add_val = sum(weights[k] for k in add_repair)
                prune_val = sum(weights[k] for k in prune_repair)
                heuristic = max(add_val, prune_val)
                if abs(exact_value - heuristic) <= 1e-8:
                    heuristic_optimal += 1
                denom = max(1.0, sum(max(0.0, w) for w in weights))
                gaps.append(max(0.0, exact_value - heuristic) / denom)
            distinct_counts.append(len(states))
        runtimes_sorted = sorted(runtimes)
        p95 = runtimes_sorted[min(len(runtimes_sorted) - 1, math.ceil(0.95 * len(runtimes_sorted)) - 1)]
        rows.append(
            {
                "n": n,
                "instances": instances,
                "pressure_points": len(pressure_grid),
                "median_ms": statistics.median(runtimes),
                "p95_ms": p95,
                "mean_distinct_states": statistics.mean(distinct_counts),
                "raw_positive_infeasible_pct": 100.0 * infeasible / solved,
                "best_sign_repair_optimal_pct": 100.0 * heuristic_optimal / solved,
                "mean_normalized_gap_pct": 100.0 * statistics.mean(gaps),
                "max_normalized_gap_pct": 100.0 * max(gaps),
            }
        )
    return rows


def _module_name(path: Path, root: Path) -> tuple[str, bool]:
    rel = path.relative_to(root)
    parts = list(rel.parts)
    is_package = parts[-1] == "__init__.py"
    if is_package:
        parts = parts[:-1]
    else:
        parts[-1] = path.stem
    return ".".join(parts), is_package


def _resolve_module(candidate: str, modules: set[str]) -> str | None:
    parts = candidate.split(".") if candidate else []
    while parts:
        name = ".".join(parts)
        if name in modules:
            return name
        parts.pop()
    return None


def _strongly_connected_components(graph: list[set[int]]) -> list[list[int]]:
    index = 0
    stack: list[int] = []
    on_stack: set[int] = set()
    indices = [-1] * len(graph)
    low = [0] * len(graph)
    components: list[list[int]] = []

    def visit(v: int) -> None:
        nonlocal index
        indices[v] = low[v] = index
        index += 1
        stack.append(v)
        on_stack.add(v)
        for w in graph[v]:
            if indices[w] < 0:
                visit(w)
                low[v] = min(low[v], low[w])
            elif w in on_stack:
                low[v] = min(low[v], indices[w])
        if low[v] == indices[v]:
            component = []
            while True:
                w = stack.pop()
                on_stack.remove(w)
                component.append(w)
                if w == v:
                    break
            components.append(component)

    for vertex in range(len(graph)):
        if indices[vertex] < 0:
            visit(vertex)
    return components


def build_cpython_import_dag() -> dict:
    """Extract and SCC-condense the Python 3.12 standard-library import graph."""
    stdlib = Path(sysconfig.get_paths()["stdlib"])
    excluded = {"site-packages", "dist-packages", "test", "tests", "idle_test"}
    files = []
    for path in sorted(stdlib.rglob("*.py")):
        rel_parts = set(path.relative_to(stdlib).parts)
        if rel_parts & excluded or "__pycache__" in rel_parts:
            continue
        files.append(path)
    records = [_module_name(path, stdlib) for path in files]
    module_to_id = {name: i for i, (name, _) in enumerate(records) if name}
    modules = set(module_to_id)
    requires = [set() for _ in module_to_id]

    for path, (module, is_package) in zip(files, records):
        if not module:
            continue
        dependent = module_to_id[module]
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=module)
        except (OSError, SyntaxError, UnicodeDecodeError):
            continue
        package_parts = module.split(".") if is_package else module.split(".")[:-1]
        for node in ast.walk(tree):
            candidates: list[str] = []
            if isinstance(node, ast.Import):
                candidates.extend(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                if node.level:
                    keep = max(0, len(package_parts) - (node.level - 1))
                    base_parts = package_parts[:keep]
                    if node.module:
                        base_parts += node.module.split(".")
                    base = ".".join(base_parts)
                else:
                    base = node.module or ""
                if base:
                    candidates.append(base)
                candidates.extend(
                    ".".join(part for part in (base, alias.name) if part)
                    for alias in node.names if alias.name != "*"
                )
            for candidate in candidates:
                prerequisite = _resolve_module(candidate, modules)
                if prerequisite is not None and prerequisite != module:
                    requires[dependent].add(module_to_id[prerequisite])

    components = _strongly_connected_components(requires)
    comp_of = {}
    for cid, component in enumerate(components):
        for node in component:
            comp_of[node] = cid
    comp_parents = [set() for _ in components]
    for dependent, deps in enumerate(requires):
        for prerequisite in deps:
            a, b = comp_of[dependent], comp_of[prerequisite]
            if a != b:
                comp_parents[a].add(b)

    children = [set() for _ in components]
    indegree = [len(ps) for ps in comp_parents]
    for dependent, ps in enumerate(comp_parents):
        for prerequisite in ps:
            children[prerequisite].add(dependent)
    queue = deque(sorted(i for i, deg in enumerate(indegree) if deg == 0))
    order = []
    while queue:
        node = queue.popleft()
        order.append(node)
        for child in sorted(children[node]):
            indegree[child] -= 1
            if indegree[child] == 0:
                queue.append(child)
    if len(order) != len(components):
        raise AssertionError("SCC condensation is not acyclic")

    new_id = {old: new for new, old in enumerate(order)}
    labels = []
    parents = []
    for old in order:
        members = sorted(records[node][0] for node in components[old])
        labels.append(members)
        parents.append(sorted(new_id[parent] for parent in comp_parents[old]))
    edge_count = sum(len(ps) for ps in parents)
    return {
        "metadata": {
            "source": "CPython 3.12.13 standard-library Python sources",
            "documentation": "https://docs.python.org/3.12/library/",
            "license": "Python Software Foundation License Version 2",
            "python_version": platform.python_version(),
            "construction": "AST import edges; tests and third-party packages excluded; SCC condensation; prerequisites first",
        },
        "nodes": [
            {"id": i, "modules": members}
            for i, members in enumerate(labels)
        ],
        "parents": parents,
        "module_nodes_before_condensation": len(module_to_id),
        "scc_nodes": len(parents),
        "edges": edge_count,
        "nontrivial_sccs": sum(len(members) > 1 for members in labels),
    }


def load_or_build_public_graph() -> dict:
    if PUBLIC_GRAPH.exists():
        return json.loads(PUBLIC_GRAPH.read_text(encoding="utf-8"))
    data = build_cpython_import_dag()
    PUBLIC_GRAPH.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def _stable_unit_interval(label: str, salt: str) -> float:
    digest = hashlib.sha256(f"{salt}:{label}".encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "big") / float(2**64 - 1)


def _induced_prerequisite_graph(
    full_parents: list[set[int]], selected: set[int]
) -> tuple[list[set[int]], list[int]]:
    ordered = sorted(selected)
    remap = {old: new for new, old in enumerate(ordered)}
    parents = [
        {remap[parent] for parent in full_parents[old] if parent in selected}
        for old in ordered
    ]
    return parents, ordered


def public_dependency_benchmark() -> dict:
    """Evaluate real import-DAG topology with deterministic synthetic weights."""
    data = load_or_build_public_graph()
    full_parents = [set(row) for row in data["parents"]]
    ancestors = ancestor_sets(full_parents)
    candidates = []
    for node in range(len(full_parents)):
        closure = set(ancestors[node]) | {node}
        if 12 <= len(closure) <= 260:
            candidates.append((len(closure), node, closure))
    candidates.sort(key=lambda row: (row[0], row[1]))
    if len(candidates) < 24:
        raise AssertionError("not enough public dependency subgraphs")
    picks = []
    used_nodes = set()
    for j in range(24):
        index = round(j * (len(candidates) - 1) / 23)
        while index < len(candidates) and candidates[index][1] in used_nodes:
            index += 1
        if index == len(candidates):
            index = round(j * (len(candidates) - 1) / 23)
            while candidates[index][1] in used_nodes:
                index -= 1
        picks.append(candidates[index])
        used_nodes.add(candidates[index][1])

    rows = []
    total_event_mismatches = 0
    for _, target, closure in picks:
        parents, ordered = _induced_prerequisite_graph(full_parents, closure)
        labels = ["+".join(data["nodes"][old]["modules"]) for old in ordered]
        n = len(parents)
        alpha = [3.0 + 7.0 * _stable_unit_interval(label, "alpha") for label in labels]
        eta = [0.35 + 1.15 * _stable_unit_interval(label, "eta") for label in labels]
        cplus = [0.35 + 1.65 * _stable_unit_interval(label, "cplus") for label in labels]
        cminus = [0.35 + 1.65 * _stable_unit_interval(label, "cminus") for label in labels]

        def least_update(state: int, pressure: float, cp, cm) -> int:
            weights = weight_vector(alpha, eta, cp, cm, state, pressure)
            least, _, _ = maximum_closure_extremes(weights, parents)
            return sum(1 << k for k in least)

        trajectory = [0.0, 7.0, 2.8, 6.2, 3.6, 5.4, 2.4, 7.4, 0.0]
        churn = {}
        for name, cp, cm in (
            ("zero_cost", [0.0] * n, [0.0] * n),
            ("switching_cost", cplus, cminus),
        ):
            state = least_update(0, trajectory[0], cp, cm)
            flips = 0
            changes = 0
            for pressure in trajectory[1:]:
                next_state = least_update(state, pressure, cp, cm)
                if next_state != state:
                    changes += 1
                    flips += (next_state ^ state).bit_count()
                state = next_state
            churn[name] = {"portfolio_changes": changes, "component_flips": flips}

        starts = {
            "increasing": least_update((1 << n) - 1, 0.0, cplus, cminus),
            "decreasing": least_update(0, 10.0, cplus, cminus),
        }
        public_events = 0
        public_cuts = 0
        public_runtime = 0.0
        for direction in ("increasing", "decreasing"):
            start_pressure, end_pressure = (
                (0.0, 10.0) if direction == "increasing" else (10.0, 0.0)
            )
            t0 = time.perf_counter()
            single = event_driven_path(
                alpha, eta, cplus, cminus, parents, starts[direction],
                start_pressure, end_pressure, "least"
            )
            public_runtime += (time.perf_counter() - t0) * 1000.0
            legacy = successive_envelope_path(
                alpha, eta, cplus, cminus, parents, starts[direction],
                start_pressure, end_pressure, "least"
            )
            if len(single["events"]) != len(legacy["events"]):
                total_event_mismatches += 1
            else:
                for a, b in zip(single["events"], legacy["events"]):
                    if a["from"] != b["from"] or a["to"] != b["to"] or abs(a["s"] - b["s"]) > 1e-8:
                        total_event_mismatches += 1
                        break
            public_events += len(single["events"])
            public_cuts += single["mincut_calls"]

        zero_flips = churn["zero_cost"]["component_flips"]
        cost_flips = churn["switching_cost"]["component_flips"]
        rows.append({
            "target": data["nodes"][target]["modules"],
            "nodes": n,
            "edges": sum(len(ps) for ps in parents),
            "single_envelope_events_two_legs": public_events,
            "single_envelope_cuts_two_legs": public_cuts,
            "single_envelope_runtime_ms_two_legs": public_runtime,
            "zero_cost_changes": churn["zero_cost"]["portfolio_changes"],
            "switching_cost_changes": churn["switching_cost"]["portfolio_changes"],
            "zero_cost_component_flips": zero_flips,
            "switching_cost_component_flips": cost_flips,
            "churn_reduction_pct": (
                100.0 * (zero_flips - cost_flips) / zero_flips if zero_flips else 0.0
            ),
        })

    return {
        "source_graph": {
            key: data[key]
            for key in ("module_nodes_before_condensation", "scc_nodes", "edges", "nontrivial_sccs")
        },
        "subgraphs": len(rows),
        "node_range": [min(row["nodes"] for row in rows), max(row["nodes"] for row in rows)],
        "median_churn_reduction_pct": statistics.median(row["churn_reduction_pct"] for row in rows),
        "mean_churn_reduction_pct": statistics.mean(row["churn_reduction_pct"] for row in rows),
        "event_sequence_mismatches": total_event_mismatches,
        "rows": rows,
    }


def six_component_path() -> dict:
    alpha = [3.0, 2.5, 2.0, 1.8, 4.0, 2.2]
    eta = [0.4, 0.5, 0.3, 0.6, 0.8, 0.5]
    cplus = [1.0, 1.5, 0.8, 0.6, 2.0, 1.2]
    cminus = [0.5, 0.8, 0.4, 0.3, 1.0, 0.6]
    parents = [set(), {0}, {0}, {1}, {1, 2}, {1}]
    ancestors = ancestor_masks(parents)
    feasible = closed_masks(6, ancestors)

    def least_map(y: int, s: float) -> int:
        return extreme_optima(feasible, weight_vector(alpha, eta, cplus, cminus, y, s))[0]

    decreasing = event_driven_path(
        alpha, eta, cplus, cminus, parents, 0, 10.0, 0.0, "least"
    )
    increasing = event_driven_path(
        alpha, eta, cplus, cminus, parents, (1 << 6) - 1, 0.0, 10.0, "least"
    )
    legacy_decreasing = successive_envelope_path(
        alpha, eta, cplus, cminus, parents, 0, 10.0, 0.0, "least"
    )
    legacy_increasing = successive_envelope_path(
        alpha, eta, cplus, cminus, parents, (1 << 6) - 1, 0.0, 10.0, "least"
    )
    records = {
        "exact": {
            "decreasing": decreasing["events"],
            "increasing": increasing["events"],
        },
        "event_driven_mincut_calls": {
            "decreasing": decreasing["mincut_calls"],
            "increasing": increasing["mincut_calls"],
        },
        "event_driven_envelope_calls": {
            "decreasing": decreasing["envelope_calls"],
            "increasing": increasing["envelope_calls"],
        },
        "successive_envelope_mincut_calls": {
            "decreasing": legacy_decreasing["mincut_calls"],
            "increasing": legacy_increasing["mincut_calls"],
        },
        "successive_envelope_calls": {
            "decreasing": legacy_decreasing["envelope_calls"],
            "increasing": legacy_increasing["envelope_calls"],
        },
        "grid_confirmation": {},
    }
    for direction, grid, start in (
        ("decreasing", [10.0 - 0.0025 * i for i in range(4001)], 0),
        ("increasing", [0.0025 * i for i in range(4001)], (1 << 6) - 1),
    ):
        y = close_mask(start, ancestors)
        events = []
        for s in grid:
            x = least_map(y, s)
            if x != y:
                events.append({"s": s, "from": y, "to": x})
                y = x
        records["grid_confirmation"][direction] = events
    return records


def absorption_characterization_witness() -> dict:
    """Exact three-state witness for necessity of the triangle inequality.

    The states are y=0, x=1, and z=2.  The strict triangle failure
    K(y,z)>K(y,x)+K(x,z) permits a value function for which x is optimal
    from y but not stable when it becomes the incumbent.
    """
    costs = {
        (0, 0): Fraction(0),
        (0, 1): Fraction(1),
        (0, 2): Fraction(3),
        (1, 0): Fraction(2),
        (1, 1): Fraction(0),
        (1, 2): Fraction(1),
        (2, 0): Fraction(2),
        (2, 1): Fraction(2),
        (2, 2): Fraction(0),
    }
    values = {0: Fraction(-10), 1: Fraction(0), 2: Fraction(3, 2)}

    def argmax_from(incumbent: int) -> list[int]:
        scores = {
            state: values[state] - costs[(incumbent, state)]
            for state in values
        }
        optimum = max(scores.values())
        return [state for state, score in scores.items() if score == optimum]

    first = argmax_from(0)
    second = argmax_from(1)
    triangle_gap = costs[(0, 2)] - costs[(0, 1)] - costs[(1, 2)]
    return {
        "triangle_gap": str(triangle_gap),
        "optimizer_from_y": first,
        "optimizer_from_x": second,
        "absorption_fails": 1 in first and 1 not in second,
    }


def exact_rational_event_certificates() -> dict:
    """Certify every six-component event with exact rational arithmetic.

    The event-driven implementation uses floating-point min cuts for speed.
    Here the reference instance is re-evaluated over ``Fraction`` values.
    For each realized transition we certify the rational breakpoint, the
    complete least/greatest argmax pair at equality, and exact canonical
    states on open intervals immediately to the left and right.
    """
    alpha = [Fraction(x) for x in ("3.0", "2.5", "2.0", "1.8", "4.0", "2.2")]
    eta = [Fraction(x) for x in ("0.4", "0.5", "0.3", "0.6", "0.8", "0.5")]
    cplus = [Fraction(x) for x in ("1.0", "1.5", "0.8", "0.6", "2.0", "1.2")]
    cminus = [Fraction(x) for x in ("0.5", "0.8", "0.4", "0.3", "1.0", "0.6")]
    parents = [set(), {0}, {0}, {1}, {1, 2}, {1}]
    ancestors = ancestor_masks(parents)
    feasible = closed_masks(6, ancestors)

    float_alpha = [float(x) for x in alpha]
    float_eta = [float(x) for x in eta]
    float_cplus = [float(x) for x in cplus]
    float_cminus = [float(x) for x in cminus]
    paths = {
        "decreasing": event_driven_path(
            float_alpha,
            float_eta,
            float_cplus,
            float_cminus,
            parents,
            0,
            10.0,
            0.0,
            "least",
        )["events"],
        "increasing": event_driven_path(
            float_alpha,
            float_eta,
            float_cplus,
            float_cminus,
            parents,
            (1 << 6) - 1,
            0.0,
            10.0,
            "least",
        )["events"],
    }

    certificates: list[dict] = []
    violations = 0
    for direction, events in paths.items():
        for event in events:
            incumbent = event["from"]
            next_state = event["to"]
            intercept = [
                alpha[k] - cplus[k]
                + (cplus[k] + cminus[k]) * ((incumbent >> k) & 1)
                for k in range(6)
            ]
            numerator = (
                fraction_mask_sum(incumbent, intercept)
                - fraction_mask_sum(next_state, intercept)
            )
            denominator = (
                fraction_mask_sum(incumbent, eta)
                - fraction_mask_sum(next_state, eta)
            )
            pressure = numerator / denominator
            weights = rational_weight_vector(
                alpha, eta, cplus, cminus, incumbent, pressure
            )
            least, greatest, optimum = extreme_optima(feasible, weights, tol=0)
            smaller = incumbent & next_state
            larger = incumbent | next_state

            line_data = {
                state: (
                    fraction_mask_sum(state, intercept),
                    fraction_mask_sum(state, eta),
                )
                for state in feasible
            }
            crossings = {Fraction(0), Fraction(10)}
            for i, state_a in enumerate(feasible):
                int_a, slope_a = line_data[state_a]
                for state_b in feasible[i + 1 :]:
                    int_b, slope_b = line_data[state_b]
                    if slope_a == slope_b:
                        continue
                    crossing = (int_a - int_b) / (slope_a - slope_b)
                    if Fraction(0) <= crossing <= Fraction(10):
                        crossings.add(crossing)
            below = max(point for point in crossings if point < pressure)
            above = min(point for point in crossings if point > pressure)
            left_probe = (below + pressure) / 2
            right_probe = (pressure + above) / 2
            left_least = extreme_optima(
                feasible,
                rational_weight_vector(
                    alpha, eta, cplus, cminus, incumbent, left_probe
                ),
                tol=0,
            )[0]
            right_least = extreme_optima(
                feasible,
                rational_weight_vector(
                    alpha, eta, cplus, cminus, incumbent, right_probe
                ),
                tol=0,
            )[0]
            passed = (
                least == smaller
                and greatest == larger
                and left_least == larger
                and right_least == smaller
                and abs(float(pressure) - event["s"]) <= 1e-10
            )
            if not passed:
                violations += 1
            certificates.append(
                {
                    "direction": direction,
                    "from": incumbent,
                    "to": next_state,
                    "breakpoint_fraction": str(pressure),
                    "breakpoint_decimal": float(pressure),
                    "least_at_breakpoint": least,
                    "greatest_at_breakpoint": greatest,
                    "left_probe_fraction": str(left_probe),
                    "left_state": left_least,
                    "right_probe_fraction": str(right_probe),
                    "right_state": right_least,
                    "optimal_value_fraction": str(optimum),
                    "verified": passed,
                }
            )
    return {
        "events": len(certificates),
        "violations": violations,
        "certificates": certificates,
    }


def rational_benchmark_certificates(instances: int = 20, n: int = 8) -> dict:
    """Globally certify every event on a seeded rational benchmark family."""
    certificates = []
    violations = 0
    for seed in range(instances):
        rng = random.Random(2_110_000 + seed)
        parents = random_prerequisites(n, rng, max_parents=2)
        ancestors = ancestor_masks(parents)
        feasible = closed_masks(n, ancestors)
        alpha = [Fraction(rng.randint(10, 90), 10) for _ in range(n)]
        eta = [Fraction(rng.randint(2, 15), 10) for _ in range(n)]
        cplus = [Fraction(rng.randint(1, 20), 10) for _ in range(n)]
        cminus = [Fraction(rng.randint(1, 20), 10) for _ in range(n)]

        def exact_extreme(incumbent: int, pressure: Fraction, selector: str) -> int:
            weights = rational_weight_vector(
                alpha, eta, cplus, cminus, incumbent, pressure
            )
            least, greatest, _ = extreme_optima(feasible, weights, tol=0)
            return least if selector == "least" else greatest

        for selector in ("least", "greatest"):
            for direction in ("increasing", "decreasing"):
                start_pressure, end_pressure, raw_start = (
                    (Fraction(0), Fraction(10), (1 << n) - 1)
                    if direction == "increasing"
                    else (Fraction(10), Fraction(0), 0)
                )
                start = exact_extreme(raw_start, start_pressure, selector)
                float_path = event_driven_path(
                    [float(x) for x in alpha],
                    [float(x) for x in eta],
                    [float(x) for x in cplus],
                    [float(x) for x in cminus],
                    parents,
                    start,
                    float(start_pressure),
                    float(end_pressure),
                    selector,
                )
                intercept = [
                    alpha[k] - cplus[k]
                    + (cplus[k] + cminus[k]) * ((start >> k) & 1)
                    for k in range(n)
                ]
                line_data = {
                    state: (
                        fraction_mask_sum(state, intercept),
                        fraction_mask_sum(state, eta),
                    )
                    for state in feasible
                }
                crossings = {Fraction(0), Fraction(10)}
                for i, state_a in enumerate(feasible):
                    int_a, slope_a = line_data[state_a]
                    for state_b in feasible[i + 1 :]:
                        int_b, slope_b = line_data[state_b]
                        if slope_a == slope_b:
                            continue
                        point = (int_a - int_b) / (slope_a - slope_b)
                        if Fraction(0) <= point <= Fraction(10):
                            crossings.add(point)
                for event_index, event in enumerate(float_path["events"]):
                    state_a, state_b = event["from"], event["to"]
                    int_a, slope_a = line_data[state_a]
                    int_b, slope_b = line_data[state_b]
                    pressure = (int_a - int_b) / (slope_a - slope_b)
                    at_weights = rational_weight_vector(
                        alpha, eta, cplus, cminus, start, pressure
                    )
                    least, greatest, optimum = extreme_optima(
                        feasible, at_weights, tol=0
                    )
                    below_candidates = [point for point in crossings if point < pressure]
                    above_candidates = [point for point in crossings if point > pressure]
                    below = max(below_candidates) if below_candidates else Fraction(0)
                    above = min(above_candidates) if above_candidates else Fraction(10)
                    left_probe = (below + pressure) / 2
                    right_probe = (pressure + above) / 2
                    left = exact_extreme(start, left_probe, selector)
                    right = exact_extreme(start, right_probe, selector)
                    equality_state = exact_extreme(start, pressure, selector)
                    expected_left = state_a if direction == "increasing" else state_b
                    expected_right = state_b if direction == "increasing" else state_a

                    def margin(probe: Fraction, chosen: int) -> Fraction:
                        weights = rational_weight_vector(
                            alpha, eta, cplus, cminus, start, probe
                        )
                        chosen_value = fraction_mask_sum(chosen, weights)
                        return min(
                            chosen_value - fraction_mask_sum(state, weights)
                            for state in feasible if state != chosen
                        ) if len(feasible) > 1 else Fraction(0)

                    left_exists = pressure > 0
                    right_exists = pressure < 10
                    left_margin = margin(left_probe, left) if left_exists else None
                    right_margin = margin(right_probe, right) if right_exists else None
                    passed = (
                        {least, greatest} == {state_a, state_b}
                        and equality_state == (least if selector == "least" else greatest)
                        and (not left_exists or (left == expected_left and left_margin > 0))
                        and (not right_exists or (right == expected_right and right_margin > 0))
                        and abs(float(pressure) - event["s"]) <= 1e-8
                    )
                    if not passed:
                        violations += 1
                    certificates.append({
                        "instance": seed,
                        "selector": selector,
                        "direction": direction,
                        "event_index": event_index,
                        "from": state_a,
                        "to": state_b,
                        "breakpoint_fraction": str(pressure),
                        "least_at_breakpoint": least,
                        "greatest_at_breakpoint": greatest,
                        "optimal_value_fraction": str(optimum),
                        "left_probe_fraction": str(left_probe),
                        "left_state": left,
                        "left_global_margin_fraction": (
                            str(left_margin) if left_margin is not None else None
                        ),
                        "right_probe_fraction": str(right_probe),
                        "right_state": right,
                        "right_global_margin_fraction": (
                            str(right_margin) if right_margin is not None else None
                        ),
                        "feasible_states_checked": len(feasible),
                        "verified": passed,
                    })
    return {
        "instances": instances,
        "selector_legs": instances * 4,
        "events": len(certificates),
        "violations": violations,
        "certificates": certificates,
    }


def main() -> None:
    results = {
        "absorption_characterization_witness": absorption_characterization_witness(),
        "exhaustive": exhaustive_verification(),
        "tie_stress": tie_stress_verification(),
        "breakpoint_envelope": breakpoint_envelope_verification(),
        "single_envelope_equivalence": single_envelope_equivalence_verification(),
        "exact_rational_event_certificates": exact_rational_event_certificates(),
        "rational_benchmark_certificates": rational_benchmark_certificates(),
        "event_path_benchmark": event_path_benchmark(),
        "scalability": scalability_experiment(),
        "public_dependency_benchmark": public_dependency_benchmark(),
        "six_component_path": six_component_path(),
    }
    OUT.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
