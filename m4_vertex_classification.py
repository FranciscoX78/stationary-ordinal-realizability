#!/usr/bin/env python3
"""
Exact classification of numerically realizable extreme stationary ordinal laws
for patterns of length m=4.

The script uses only Python's standard library and exact finite combinatorics.

Two independent enumerations are compared:

A. Enumerate all labeled simple cycles of the overlap multigraph Ov(4), then
   apply the phase-comparison acyclicity criterion.

B. Enumerate all circular permutations of lengths 4, 5, and 6, retain those
   whose cyclic length-3 ordinal patterns are pairwise distinct, and construct
   the induced cycles of length-4 patterns.

The two methods must return exactly the same 30 realizable cycles.
"""

from __future__ import annotations

import csv
import hashlib
import itertools
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Sequence


M = 4
OUT = Path(__file__).resolve().parent
VERTICES_CSV = OUT / "m4_all_vertices.csv"
REPORT_PATH = OUT / "m4_classification_report.txt"


def pattern(values: Sequence[int]) -> tuple[int, ...]:
    """Ordinal pattern, represented by ranks 1,...,n."""
    ordered = sorted(values)
    rank = {value: i + 1 for i, value in enumerate(ordered)}
    return tuple(rank[value] for value in values)


def prefix(edge: tuple[int, ...]) -> tuple[int, ...]:
    return pattern(edge[:-1])


def suffix(edge: tuple[int, ...]) -> tuple[int, ...]:
    return pattern(edge[1:])


def rotations(seq: tuple) -> list[tuple]:
    return [seq[i:] + seq[:i] for i in range(len(seq))]


def canonical_cycle(edges: Sequence[tuple[int, ...]]) -> tuple[tuple[int, ...], ...]:
    """Quotient a directed cycle only by cyclic change of starting point."""
    cycle = tuple(edges)
    return min(rotations(cycle))


def canonical_word(word: Sequence[int]) -> tuple[int, ...]:
    """Canonical representative of a circular word."""
    return min(rotations(tuple(word)))


def build_overlap_graph():
    vertices = list(itertools.permutations(range(1, M)))
    edges = list(itertools.permutations(range(1, M + 1)))
    outgoing = defaultdict(list)
    for edge in edges:
        outgoing[prefix(edge)].append((suffix(edge), edge))
    return vertices, edges, outgoing


def enumerate_labeled_simple_cycles():
    """Enumerate simple cycles in the directed multigraph; labels distinguish edges."""
    vertices, _, outgoing = build_overlap_graph()
    cycles: set[tuple[tuple[int, ...], ...]] = set()

    for start in vertices:
        def dfs(vertex, visited, edge_sequence):
            for next_vertex, edge in outgoing[vertex]:
                if next_vertex == start:
                    cycles.add(canonical_cycle(edge_sequence + (edge,)))
                elif next_vertex not in visited:
                    dfs(next_vertex, visited | {next_vertex}, edge_sequence + (edge,))

        dfs(start, {start}, tuple())

    return cycles


def phase_comparison_graph(cycle):
    """
    Vertices are phases modulo the cycle length.
    Add u -> v whenever one of the prescribed ordinal patterns requires X_u < X_v.
    """
    ell = len(cycle)
    adjacency = [set() for _ in range(ell)]

    for phase, edge in enumerate(cycle):
        for i in range(M):
            for j in range(M):
                if edge[i] < edge[j]:
                    adjacency[(phase + i) % ell].add((phase + j) % ell)

    return adjacency


def acyclic(adjacency) -> bool:
    indegree = [0] * len(adjacency)
    for u, neighbors in enumerate(adjacency):
        for v in neighbors:
            indegree[v] += 1

    queue = deque(i for i, degree in enumerate(indegree) if degree == 0)
    visited = 0

    while queue:
        u = queue.popleft()
        visited += 1
        for v in adjacency[u]:
            indegree[v] -= 1
            if indegree[v] == 0:
                queue.append(v)

    return visited == len(adjacency)


def shortest_directed_cycle_length(adjacency):
    """Exact shortest directed-cycle length; None means acyclic."""
    n = len(adjacency)
    best = None

    for start in range(n):
        if start in adjacency[start]:
            best = 1 if best is None else min(best, 1)

        distance = [-1] * n
        queue = deque()
        for v in adjacency[start]:
            if distance[v] == -1:
                distance[v] = 1
                queue.append(v)

        while queue:
            u = queue.popleft()
            if u == start:
                best = distance[u] if best is None else min(best, distance[u])
                break
            if best is not None and distance[u] + 1 >= best:
                continue
            for v in adjacency[u]:
                if distance[v] == -1:
                    distance[v] = distance[u] + 1
                    queue.append(v)

    return best


def induced_cycle_from_circular_word(word):
    """
    Construct the cycle of length-4 patterns induced by a periodic word.
    It is a simple overlap cycle iff its cyclic length-3 states are pairwise distinct.
    """
    ell = len(word)
    if ell < M:
        return None

    edges = []
    states = []

    for phase in range(ell):
        window = [word[(phase + i) % ell] for i in range(M)]
        if len(set(window)) < M:
            return None
        edge = pattern(window)
        edges.append(edge)
        states.append(prefix(edge))

    if len(set(states)) != ell:
        return None

    for phase, edge in enumerate(edges):
        if suffix(edge) != states[(phase + 1) % ell]:
            return None

    return canonical_cycle(edges)


def enumerate_by_circular_words():
    cycle_to_word = {}

    # A simple cycle of Ov(4) has at most |S_3|=6 vertices.
    for ell in range(4, 7):
        # Fix the smallest symbol at position zero to quotient by circular rotation.
        for tail in itertools.permutations(range(2, ell + 1)):
            word = (1,) + tail
            cycle = induced_cycle_from_circular_word(word)
            if cycle is not None:
                previous = cycle_to_word.setdefault(cycle, canonical_word(word))
                assert previous == canonical_word(word), "Non-unique circular word found."

    return cycle_to_word


def complement_pattern(pi):
    size = len(pi)
    return tuple(size + 1 - value for value in pi)


def reverse_pattern(pi):
    return tuple(reversed(pi))


def transform_cycle(cycle, transformation):
    if transformation == "identity":
        transformed = tuple(cycle)
    elif transformation == "amplitude":
        transformed = tuple(complement_pattern(edge) for edge in cycle)
    elif transformation == "time":
        transformed = tuple(reverse_pattern(edge) for edge in reversed(cycle))
    elif transformation == "both":
        transformed = tuple(
            complement_pattern(reverse_pattern(edge)) for edge in reversed(cycle)
        )
    else:
        raise ValueError(transformation)

    return canonical_cycle(transformed)


def text_pattern(pi):
    return "".join(map(str, pi))


def text_cycle(cycle):
    return " -> ".join(text_pattern(edge) for edge in cycle)


def classify():
    all_cycles = enumerate_labeled_simple_cycles()
    realizable_a = {
        cycle for cycle in all_cycles if acyclic(phase_comparison_graph(cycle))
    }

    cycle_to_word = enumerate_by_circular_words()
    realizable_b = set(cycle_to_word)

    # Independent methods must agree exactly.
    assert realizable_a == realizable_b

    # Exact global checks.
    assert len(all_cycles) == 160
    assert len(realizable_a) == 30
    assert Counter(map(len, all_cycles)) == {
        1: 2, 2: 6, 3: 26, 4: 20, 5: 34, 6: 72
    }
    assert Counter(map(len, realizable_a)) == {4: 4, 5: 6, 6: 20}

    # Symmetry orbits under time reversal and amplitude inversion.
    transformations = ("identity", "amplitude", "time", "both")
    unseen = set(realizable_a)
    orbits = []

    while unseen:
        representative = min(unseen)
        orbit = {
            transform_cycle(representative, transformation)
            for transformation in transformations
        }
        assert orbit <= realizable_a
        orbits.append(sorted(orbit))
        unseen -= orbit

    orbits.sort(key=lambda orbit: (len(orbit[0]), orbit[0]))
    assert len(orbits) == 9
    assert Counter((len(o[0]), len(o)) for o in orbits) == {
        (4, 2): 2,
        (5, 2): 1,
        (5, 4): 1,
        (6, 4): 5,
    }

    orbit_of = {}
    for orbit_id, orbit in enumerate(orbits, 1):
        for cycle in orbit:
            orbit_of[cycle] = orbit_id

    # Full vertex table.
    with VERTICES_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "vertex_id",
                "cycle_length",
                "cycle",
                "realizable",
                "shortest_comparison_cycle",
                "periodic_word",
                "symmetry_orbit",
            ],
        )
        writer.writeheader()

        for vertex_id, cycle in enumerate(
            sorted(all_cycles, key=lambda c: (len(c), c)), 1
        ):
            graph = phase_comparison_graph(cycle)
            is_realizable = cycle in realizable_a
            writer.writerow(
                {
                    "vertex_id": vertex_id,
                    "cycle_length": len(cycle),
                    "cycle": text_cycle(cycle),
                    "realizable": int(is_realizable),
                    "shortest_comparison_cycle": (
                        "" if is_realizable else shortest_directed_cycle_length(graph)
                    ),
                    "periodic_word": (
                        "".join(map(str, cycle_to_word[cycle]))
                        if is_realizable
                        else ""
                    ),
                    "symmetry_orbit": orbit_of.get(cycle, ""),
                }
            )

    # Symmetry-class representatives and orbit sizes are recorded in the report below.

    summary = []
    summary.append("EXACT CLASSIFICATION FOR m=4")
    summary.append("=" * 36)
    summary.append("")
    summary.append("All labeled simple cycles of Ov(4): 160")
    summary.append("Numerically realizable extreme laws: 30")
    summary.append("Non-realizable extreme laws: 130")
    summary.append("Symmetry classes among realizable laws: 9")
    summary.append("")
    summary.append("By cycle length:")
    summary.append("length | total | realizable | non-realizable")
    for ell in range(1, 7):
        total = sum(len(cycle) == ell for cycle in all_cycles)
        real = sum(len(cycle) == ell for cycle in realizable_a)
        summary.append(f"{ell:>6} | {total:>5} | {real:>10} | {total-real:>14}")
    summary.append("")
    summary.append("Independent verification:")
    summary.append(
        "Method A (overlap cycles + comparison acyclicity) and Method B "
        "(circular words + distinct cyclic triple patterns) agree exactly."
    )
    summary.append("")
    summary.append("Nine symmetry-class representatives:")
    for orbit_id, orbit in enumerate(orbits, 1):
        representative = min(orbit)
        word = "".join(map(str, cycle_to_word[representative]))
        summary.append(
            f"{orbit_id}. period {len(representative)}, orbit size {len(orbit)}, "
            f"word {word}: {text_cycle(representative)}"
        )

    REPORT_PATH.write_text("\n".join(summary) + "\n", encoding="utf-8")

    return all_cycles, realizable_a, cycle_to_word, orbits


if __name__ == "__main__":
    all_cycles, realizable, cycle_to_word, orbits = classify()
    print(REPORT_PATH.read_text(encoding="utf-8"))
