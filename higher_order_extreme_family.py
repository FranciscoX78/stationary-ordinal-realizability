#!/usr/bin/env python3
"""Exact finite verification of the universal minimum-period family.

For each m >= 4, the circular word (1,2,...,m-2,m,m-1) is checked to induce
m pairwise distinct overlap states of order m-1 and therefore a simple cycle
of length m in Ov(m).
"""
from __future__ import annotations
import argparse


def pattern(values):
    ordered = sorted(values)
    rank = {v: i + 1 for i, v in enumerate(ordered)}
    return tuple(rank[v] for v in values)


def universal_word(m: int):
    if m < 4:
        raise ValueError("m must be at least 4")
    return tuple(range(1, m - 1)) + (m, m - 1)


def rotations(word):
    n = len(word)
    return [word[r:] + word[:r] for r in range(n)]


def verify(m: int):
    word = universal_word(m)
    edges = rotations(word)
    states = [pattern(edge[:-1]) for edge in edges]
    suffixes = [pattern(edge[1:]) for edge in edges]
    assert len(set(edges)) == m
    assert len(set(states)) == m
    assert all(suffixes[r] == states[(r + 1) % m] for r in range(m))
    return word, edges, states


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-m", type=int, default=20)
    args = parser.parse_args()
    if args.max_m < 4:
        raise SystemExit("--max-m must be at least 4")
    for m in range(4, args.max_m + 1):
        word, _, _ = verify(m)
        print(f"m={m}: verified simple period-{m} cycle from {''.join(map(str, word))}")


if __name__ == "__main__":
    main()
