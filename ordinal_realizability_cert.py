from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd
from functools import reduce
from typing import Iterable, Sequence


PATTERNS = ("123", "132", "213", "231", "312", "321")


def lcm(a: int, b: int) -> int:
    return abs(a * b) // gcd(a, b) if a and b else 0


def lcm_many(values: Iterable[int]) -> int:
    return reduce(lcm, values, 1)


def ordinal_pattern(values: Sequence[Fraction | int]) -> str:
    if len(values) != 3:
        raise ValueError("This verifier is for patterns of length 3.")
    if len(set(values)) != 3:
        raise ValueError(f"Tie in triple {values}.")
    order = {idx: rank + 1 for rank, idx in enumerate(sorted(range(3), key=lambda i: values[i]))}
    return "".join(str(order[i]) for i in range(3))


@dataclass(frozen=True)
class Certificate:
    target: tuple[Fraction, ...]
    counts: tuple[int, ...]
    increments: tuple[int, ...]
    levels: tuple[int, ...]

    def verify(self) -> None:
        if len(self.target) != 6 or len(self.counts) != 6:
            raise AssertionError("Expected six probabilities/counts.")
        if any(q < 0 for q in self.target) or sum(self.target) != 1:
            raise AssertionError("Invalid target probability vector.")
        if sum(self.increments) != 0:
            raise AssertionError("Increment cycle does not close.")
        n = len(self.increments)
        if len(self.levels) != n:
            raise AssertionError("Level/increment length mismatch.")
        for i in range(n):
            if self.levels[(i + 1) % n] - self.levels[i] != self.increments[i]:
                raise AssertionError("Levels do not integrate increments cyclically.")
        observed = {pat: 0 for pat in PATTERNS}
        for i in range(n):
            triple = (self.levels[i], self.levels[(i + 1) % n], self.levels[(i + 2) % n])
            observed[ordinal_pattern(triple)] += 1
        obs_counts = tuple(observed[p] for p in PATTERNS)
        if obs_counts != self.counts:
            raise AssertionError(f"Count mismatch: expected {self.counts}, got {obs_counts}")
        obs_prob = tuple(Fraction(c, n) for c in obs_counts)
        if obs_prob != self.target:
            raise AssertionError(f"Probability mismatch: expected {self.target}, got {obs_prob}")


def candidate_conditions(q: Sequence[Fraction]) -> bool:
    a, b, c, d, e, f = q
    return (
        all(x >= 0 for x in q)
        and sum(q) == 1
        and b + d == c + e
        and b + d > 0
        and (f > 0 or (d > 0 and e > 0))
        and (a > 0 or (b > 0 and c > 0))
    )


def _fill_labels(length: int, count_first: int, first: str, second: str, reserved: dict[int, str]) -> list[str]:
    labels: list[str | None] = [None] * length
    for idx, value in reserved.items():
        if idx < 0 or idx >= length:
            raise ValueError("Reserved index outside label array.")
        if labels[idx] is not None and labels[idx] != value:
            raise ValueError("Conflicting reservations.")
        labels[idx] = value
    used_first = sum(v == first for v in labels)
    used_second = sum(v == second for v in labels)
    total_first = count_first
    total_second = length - count_first
    if used_first > total_first or used_second > total_second:
        raise ValueError("Reservations exceed requested counts.")
    need_first = total_first - used_first
    for i in range(length):
        if labels[i] is None:
            if need_first > 0:
                labels[i] = first
                need_first -= 1
            else:
                labels[i] = second
    assert all(v is not None for v in labels)
    out = [str(v) for v in labels]
    if out.count(first) != total_first or out.count(second) != total_second:
        raise AssertionError("Label fill failed.")
    return out


def _topological_weights(n: int, edges: list[tuple[int, int]]) -> list[int]:
    succ = [[] for _ in range(n)]
    indeg = [0] * n
    for u, v in edges:
        if u == v:
            raise ValueError("Self-loop in strict comparison graph.")
        succ[u].append(v)
        indeg[v] += 1
    queue = [i for i, d in enumerate(indeg) if d == 0]
    order: list[int] = []
    while queue:
        u = queue.pop()
        order.append(u)
        for v in succ[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                queue.append(v)
    if len(order) != n:
        raise ValueError("Comparison graph is cyclic.")
    w = [1] * n
    for u in order:
        for v in succ[u]:
            w[v] = max(w[v], w[u] + 1)
    for u, v in edges:
        if not w[u] < w[v]:
            raise AssertionError("Topological weights do not satisfy strict edge.")
    return w


def rational_certificate(probabilities: Sequence[Fraction | int | str]) -> Certificate:
    q = tuple(Fraction(x) for x in probabilities)
    if len(q) != 6:
        raise ValueError("Order must be (123,132,213,231,312,321).")
    if not candidate_conditions(q):
        raise ValueError("The vector does not satisfy the ternary realizability conditions.")

    den = lcm_many(x.denominator for x in q)
    base = [int(x * den) for x in q]
    # The factor 2 guarantees enough distinct reserved transitions/internal increments
    # in all four construction cases, without changing probabilities.
    A, B, C, D, E, F = [2 * x for x in base]
    T = B + D
    assert T == C + E and T > 0

    p_len = [1] * T
    n_len = [1] * T
    p_len[0] += A
    n_len[0] += F

    alpha_res: dict[int, str] = {}  # + to -: B means p>n; D means p<n
    beta_res: dict[int, str] = {}   # - to +: C means next p>n; E means next p<n

    if A > 0 and F == 0:
        # negative sink n_0
        alpha_res[0] = "D"
        beta_res[0] = "E"
    elif A == 0 and F > 0:
        # positive sink p_0
        alpha_res[0] = "B"
        beta_res[T - 1] = "C"
    elif A == 0 and F == 0:
        # one positive sink p_0 and one negative sink n_1
        if T < 4:
            raise AssertionError("Doubling plus B,C,D,E>0 should imply T>=4.")
        alpha_res[0] = "B"
        beta_res[T - 1] = "C"
        alpha_res[1] = "D"
        beta_res[1] = "E"

    alpha = _fill_labels(T, B, "B", "D", alpha_res)
    beta = _fill_labels(T, C, "C", "E", beta_res)

    signs: list[int] = []
    p_start: list[int] = []
    p_end: list[int] = []
    n_start: list[int] = []
    n_end: list[int] = []
    p_internal: list[int] = []
    n_internal: list[int] = []

    for i in range(T):
        p_start.append(len(signs))
        signs.extend([1] * p_len[i])
        p_end.append(len(signs) - 1)
        if p_len[i] >= 3:
            p_internal.append(p_start[-1] + 1)

        n_start.append(len(signs))
        signs.extend([-1] * n_len[i])
        n_end.append(len(signs) - 1)
        if n_len[i] >= 3:
            n_internal.append(n_start[-1] + 1)

    nvars = len(signs)
    edges: list[tuple[int, int]] = []  # smaller magnitude -> larger magnitude
    for i in range(T):
        p = p_end[i]
        n = n_start[i]
        if alpha[i] == "B":
            edges.append((n, p))
        else:
            edges.append((p, n))

        n2 = n_end[i]
        p2 = p_start[(i + 1) % T]
        if beta[i] == "C":
            edges.append((n2, p2))
        else:
            edges.append((p2, n2))

    weights = _topological_weights(nvars, edges)

    pos = [i for i, s in enumerate(signs) if s > 0]
    neg = [i for i, s in enumerate(signs) if s < 0]

    if A > 0 and F > 0:
        pf = p_internal[0]
        nf = n_internal[0]
        p0 = sum(weights[i] for i in pos if i != pf)
        n0 = sum(weights[i] for i in neg if i != nf)
        weights[pf] = n0 + 1
        weights[nf] = p0 + 1
    elif A > 0 and F == 0:
        pf = p_internal[0]
        nsink = n_start[0]
        p0 = sum(weights[i] for i in pos if i != pf)
        n0 = sum(weights[i] for i in neg)
        if n0 <= p0:
            weights[nsink] += p0 - n0 + 1
            n0 = sum(weights[i] for i in neg)
        weights[pf] = n0 - p0
    elif A == 0 and F > 0:
        nf = n_internal[0]
        psink = p_start[0]
        p0 = sum(weights[i] for i in pos)
        n0 = sum(weights[i] for i in neg if i != nf)
        if p0 <= n0:
            weights[psink] += n0 - p0 + 1
            p0 = sum(weights[i] for i in pos)
        weights[nf] = p0 - n0
    else:
        psink = p_start[0]
        nsink = n_start[1]
        p0 = sum(weights[i] for i in pos)
        n0 = sum(weights[i] for i in neg)
        if p0 < n0:
            weights[psink] += n0 - p0
        elif n0 < p0:
            weights[nsink] += p0 - n0

    for u, v in edges:
        if not weights[u] < weights[v]:
            raise AssertionError("Balancing destroyed a strict comparison.")
    if any(w <= 0 for w in weights):
        raise AssertionError("All magnitudes must be positive.")

    increments = tuple(signs[i] * weights[i] for i in range(nvars))
    if sum(increments) != 0:
        raise AssertionError(f"Construction failed to balance: {sum(increments)}")

    levels = [0]
    for z in increments[:-1]:
        levels.append(levels[-1] + z)

    cert = Certificate(
        target=q,
        counts=(A, B, C, D, E, F),
        increments=increments,
        levels=tuple(levels),
    )
    cert.verify()
    return cert


def exhaustive_self_test(max_total_base: int = 14) -> int:
    checked = 0
    for total in range(1, max_total_base + 1):
        for A in range(total + 1):
            for B in range(total - A + 1):
                for C in range(total - A - B + 1):
                    for D in range(total - A - B - C + 1):
                        for E in range(total - A - B - C - D + 1):
                            F = total - A - B - C - D - E
                            if B + D != C + E:
                                continue
                            q = tuple(Fraction(x, total) for x in (A, B, C, D, E, F))
                            checked += 1
                            if candidate_conditions(q):
                                rational_certificate(q).verify()
    return checked


if __name__ == "__main__":
    examples = [
        ("1/4", "0", "0", "1/4", "1/4", "1/4"),
        ("0", "1/4", "1/4", "1/4", "1/4", "0"),
        ("1/3", "1/6", "1/6", "1/6", "1/6", "0"),
    ]
    for q in examples:
        cert = rational_certificate(q)
        print("target:", cert.target)
        print("period:", len(cert.increments))
        print("increments:", cert.increments)
        print("levels:", cert.levels)
        print()
    print("exhaustive count vectors checked:", exhaustive_self_test(12))
