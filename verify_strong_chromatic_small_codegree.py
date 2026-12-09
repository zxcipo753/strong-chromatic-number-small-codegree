#!/usr/bin/env python3
"""Finite checks for The strong chromatic number of graphs with small codegree.

Only the Python standard library is required. Rational intervals certify the
exact integer updates in the nibble without expanding powers of enormous degree.
"""
# SPDX-License-Identifier: MIT

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from itertools import combinations, product
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path
from random import Random


def choose(n, k):
    return comb(n, k) if n >= k else 0


def check_set_system(rows, point_count, t):
    """Count point/tuple incidences in both orders, including repeated rows."""
    multiplicities = [sum(point in row for row in rows)
                      for point in range(point_count)]
    by_point = sum(choose(count, t) for count in multiplicities)
    by_tuple = sum(len(set.intersection(*subfamily))
                   for subfamily in combinations(rows, t))
    assert by_point == by_tuple
    low, extra = divmod(sum(multiplicities), point_count)
    balanced = ((point_count - extra) * choose(low, t)
                + extra * choose(low + 1, t))
    assert by_point >= balanced >= point_count * choose(low, t)

    mean = Fraction(sum(multiplicities), point_count)
    if mean < 2 * t:
        return False
    for offset in range(t):
        assert floor(mean) - offset >= mean / 2
    assert by_point >= point_count * (mean / 2) ** t / factorial(t)
    return True


def source_checks():
    systems = falling = differences = 0
    for t in range(2, 7):
        for n in range(33):
            first = choose(n + 1, t) - choose(n, t)
            second = choose(n + 2, t) - choose(n + 1, t)
            assert second >= first == choose(n, t - 1)
            differences += 1
        assert Fraction(1, 2 ** t * 3 ** (t - 1)) == Fraction(3, 6 ** t)

    # All ordered 3-row systems on 3 points, including empty and identical rows.
    subsets = [set(i for i in range(3) if mask & (1 << i)) for mask in range(8)]
    for rows in product(subsets, repeat=3):
        for t in (2, 3):
            falling += check_set_system(rows, 3, t)
            systems += 1

    rng = Random(481)
    for points in range(1, 11):
        for count in range(2, 20):
            rows = [{i for i in range(points) if rng.randrange(3)}
                    for _ in range(count)]
            for t in range(2, min(4, count) + 1):
                falling += check_set_system(rows, points, t)
                systems += 1

    # Actual threshold implications on finite incidence systems, with rational h.
    # One family has only singletons; another has a dense source and disjoint rows.
    implications = nonvacuous = 0
    for d in (6, 12, 24):
        for rows in ([{i} for i in range(2 * d)],
                     [set(range(d))] + [{d + i} for i in range(d)],
                     [set(range(d)) for _ in range(5)]):
            for t in (2, 3, 4):
                codeg = max((len(set.intersection(*subfamily))
                             for subfamily in combinations(rows, t)), default=0)
                for h in (Fraction(1, 4), Fraction(1, 2), Fraction(1)):
                    implications += 1
                    if codeg <= (h / 6) ** t * d:
                        assert sum(len(row) >= h * d for row in rows) < ceil(6 * t / h)
                        nonvacuous += 1
    assert falling and nonvacuous
    return {"set_system_tuple_tests": systems, "large_mean_products": falling,
            "discrete_difference_tests": differences, "threshold_cases": implications,
            "threshold_hypotheses_met": nonvacuous}


def hierarchy_checks():
    """Exercise the localization algebra for rational admissible input ratios."""
    cases = []
    for t in (2, 3, 5):
        for a in (Fraction(1, 4), Fraction(1, 7), Fraction(1, 32)):
            for gamma in (a / 16, a / 4096):
                P = 100 * (t + 1)
                c0 = 12
                xi = min(gamma, a) / 100
                b = ceil(10 * (c0 + 2) / a)
                theta = min(Fraction(1, 2), gamma / (10 * b))
                w = xi / (16 * b)
                ell = 4 * P + 10
                eta = theta * w / (8 * ell)
                m_theta = ceil(6 * t / theta)
                degree_j = ceil(ceil(6 * t / eta) / eta)
                loss = c0 * m_theta + degree_j * b / eta
                lower = 8 * (loss + P + 1)
                q = b * (1 + floor(lower / b))
                kappa = min((eta / (6 * q)) ** t, gamma / (4 * q))

                assert q % b == 0 and q - b <= lower < q
                assert 0 < eta < theta <= Fraction(1, 2)
                assert kappa <= (eta / (6 * q)) ** t and q * kappa <= gamma / 4
                assert 2 * eta / theta == w / (4 * ell)
                assert loss < Fraction(q, 8) and loss + Fraction(q, 2) < q
                assert b * w == xi / 16
                assert a * b / 2 - 3 * xi >= c0
                assert Fraction(1, 1 + a) <= 1 - a / 2
                assert 1 - a / 2 + 3 * xi <= 1 - a / 3
                assert b * theta + 2 * xi <= gamma and q * kappa + xi <= gamma
                assert a / 3 - gamma >= a / 8
                assert Fraction(ell, 2) > P and Fraction(ceil(Fraction(q, 2)), 2) > P
                assert Fraction(11, 30) * (10 * P) > P

                # Both an exact-square boundary and a square between q-multiples.
                for root_offset in (0, q // 3):
                    root = 64 * q + root_offset
                    d = root * root + root_offset
                    g = q * (isqrt(d) // q)
                    r = ceil((1 + a) * d / g)
                    k = g * r
                    eps = 4 * a
                    assert (1 + a) * d <= k < (1 + a) * d + g <= (1 + 2 * a) * d
                    assert (1 + a) * d + g <= floor((1 + eps) * d)
                    assert b * r - Fraction(b * d, g) - 3 * xi * r >= c0 * r
                    assert Fraction(d, g) + 3 * xi * r <= (1 - a / 3) * r
                    assert b * theta * d / g + 2 * xi * r <= gamma * r
                    assert q * kappa * d / g + xi * r <= gamma * r
                    assert 3 * (10 * (5 * d) ** (3 * t + 22) + 1) <= d ** P
                cases.append({"t": t, "a": str(a), "gamma": str(gamma),
                              "menu_size": str(q), "kappa": str(kappa)})
    return {"parameter_sets": cases, "rounded_scales": 2 * len(cases)}


def exponential_bounds(c, terms=32):
    """Bracket exp(-c) by consecutive alternating partial sums."""
    assert 0 < c < 1 and terms % 2 == 0
    term = total = Fraction(1)
    for j in range(1, terms + 1):
        term *= -c / j
        total += term
    return total - term * c / (terms + 1), total


def survival_bounds(d, c, exp_bounds):
    """Exact enclosure of k0 = (1-c/d)^d.

    For u=c/d<=1/2, integration of 1/(1-u) gives
    -u-u^2 <= log(1-u) <= -u. Also exp(-c^2/d) >= 1-c^2/d.
    """
    lo, hi = exp_bounds
    return max(1 - c, lo * (1 - c * c / d)), hi


def rounded_pair(bound, d, length, shrink, tau):
    return ceil((bound - shrink) * d), floor((bound - tau) * length)


def certified_update(d, length, c, shrink, tau, exp_bounds):
    """Return exact updates. Refine by finite binomial sums near a boundary."""
    lo, hi = survival_bounds(d, c, exp_bounds)
    lower = rounded_pair(lo, d, length, shrink, tau)
    upper = rounded_pair(hi, d, length, shrink, tau)
    if lower == upper:
        return lower, False

    term = partial = Fraction(1)
    for j in range(1, d + 1):
        term *= -c * (d - j + 1) / (d * j)
        partial += term
        if j == d:
            return rounded_pair(partial, d, length, shrink, tau), True
        if j % 2:
            lo = max(lo, partial)
        else:
            hi = min(hi, partial)
        lower = rounded_pair(lo, d, length, shrink, tau)
        if lower == rounded_pair(hi, d, length, shrink, tau):
            return lower, True
    raise AssertionError("empty binomial expansion")


def matching_cover_enumeration(c):
    """Check survival laws and neighbor charges on every activation of a small cover."""
    parts = ((0, 1), (2, 3), (4, 5))
    n = sum(map(len, parts))
    adj = adjacency(n, [(0, 2), (1, 3), (0, 4), (2, 5), (3, 4)])
    d = max(map(len, adj))
    assert common_degree(adj, 2) == 1
    owner = {v: i for i, part in enumerate(parts) for v in part}
    padded = []
    bit_count = n
    for row in adj:
        new_bits = d - len(row)
        padded.append(row | set(range(bit_count, bit_count + new_bits)))
        bit_count += new_bits
    p = c / d
    k0 = (1 - p) ** d
    mass = [p ** j * (1 - p) ** (bit_count - j) for j in range(bit_count + 1)]
    hist = [[Fraction() for _ in range(len(part) + 1)] for part in parts]
    for mask in range(1 << bit_count):
        active = {j for j in range(bit_count) if mask & (1 << j)}
        selected = set()
        residual = set()
        for i, part in enumerate(parts):
            eligible = [v for v in part if padded[v].isdisjoint(active)]
            hist[i][len(eligible)] += mass[len(active)]
            offers = [v for v in part if v in active and adj[v].isdisjoint(active)]
            if offers:
                selected.add(offers[0])
            else:
                residual.update(eligible)
        assert all(adj[v].isdisjoint(selected | residual) for v in selected)
        for row in adj:
            neighbor_parts = [parts[owner[y]] for y in row]
            assert len(neighbor_parts) == len(set(neighbor_parts))
            union = {v for part in neighbor_parts for v in part}
            no_activity = sum(padded[y].isdisjoint(active) and active.isdisjoint(parts[owner[y]])
                              for y in row)
            conflicting = sum(not adj[v].isdisjoint(active) for v in active & union)
            assert len(row & residual) <= no_activity + conflicting
    for part, distribution in zip(parts, hist):
        length = len(part)
        assert distribution == [comb(length, j) * k0 ** j * (1 - k0) ** (length - j)
                                for j in range(length + 1)]
    return {"activations": 1 << bit_count, "binomial_marginals": len(parts),
            "residual_degree_checks": n * (1 << bit_count)}


def nibble_checks():
    c = Fraction(1, 1000)
    exp_bounds = exponential_bounds(c)
    direct = 0
    for d in (2, 3, 17, 63, 251, 1024):
        k0 = (1 - c / d) ** d
        lo, hi = survival_bounds(d, c, exp_bounds)
        assert lo <= k0 <= hi
        for length in (1, d, 8 * d - 1):
            shrink, tau = c / 8, c / 200
            step, _ = certified_update(d, length, c, shrink, tau, exp_bounds)
            assert step == rounded_pair(k0, d, length, shrink, tau)
            assert (1 - c / d) ** length <= 1 - c * length / (2 * d)
            direct += 1

    # Exercise the refinement with a rounding boundary inside the first interval.
    d = 17
    k0 = (1 - c / d) ** d
    lo, _ = survival_bounds(d, c, exp_bounds)
    shift = (k0 + lo) / 2 - Fraction(d - 1, d)
    step, refined = certified_update(d, d, c, shift, c / 200, exp_bounds)
    assert refined and step == rounded_pair(k0, d, d, shift, c / 200)

    sequences = []
    for beta, initial_degree in ((Fraction(1), 10 ** 28), (Fraction(1, 2), 10 ** 47)):
        b_star = min(beta, 1) / 2
        tau = c * b_star / 100
        shrink = c * b_star / 4
        d = initial_degree
        length = ceil(b_star * d)
        rounds = refinements = 0
        digest = hashlib.sha256()
        while length < 8 * d:
            assert length >= b_star * d
            assert min(length, d) * tau >= 1
            lo, hi = survival_bounds(d, c, exp_bounds)
            assert 1 - c <= lo <= hi <= 1
            u = c * length / d
            assert u < 8 * c < 1
            # (1-p)^length <= 1/(1+u) <= 1-u/2, for 0<=u<=1.
            assert 1 / (1 + u) <= 1 - u / 2
            assert lo * u / 2 - 32 * c * u - 2 * tau >= shrink
            (next_d, next_length), refined = certified_update(
                d, length, c, shrink, tau, exp_bounds)
            assert Fraction(99, 100) * d <= next_d < d
            assert next_length < length
            assert next_length * d >= (1 + tau) * length * next_d
            digest.update(("%d %d %d %d\n" % (d, length, next_d, next_length)).encode("ascii"))
            d, length = next_d, next_length
            rounds += 1
            refinements += int(refined)
        # e < 3 provides a stronger rational inequality than the final LLL test.
        final_lll = Fraction(3 * (2 * length * d + 1), length * length)
        assert length >= 8 * d and final_lll < 1
        sequences.append({"beta": str(beta), "b_star": str(b_star), "c": str(c),
                          "tau": str(tau), "initial_D": str(initial_degree),
                          "rounds": rounds, "final_D": str(d), "final_length": str(length),
                          "final_LLL_rational_upper_bound": str(final_lll),
                          "binomial_refinements": refinements, "updates_sha256": digest.hexdigest()})
    return {"finite_cover": matching_cover_enumeration(c),
            "direct_power_cases": direct, "boundary_refinement_test": True,
            "complete_sequences": sequences}


def repair(slots, threatened, neighbors, frozen):
    """Fix the frozen vertices and fill every threatened bin with nonneighbors."""
    r = len(slots[0])
    result = [[] for _ in slots]
    mobile = []
    for j, row in enumerate(slots):
        assert len(row) == r
        for v in row:
            if v in frozen:
                if j in threatened:
                    raise ValueError("frozen occupant in a threatened bin")
                result[j].append(v)
            else:
                mobile.append(v)
    if not threatened:
        return [list(row) for row in slots]
    good = [v for v in mobile if v not in neighbors]
    if len(good) < r * len(threatened):
        raise ValueError("insufficient movable nonneighbors")
    used = set()
    for j in sorted(threatened):
        for _ in range(r):
            v = good.pop()
            used.add(v)
            result[j].append(v)
    remaining = [v for v in mobile if v not in used]
    for row in result:
        while len(row) < r:
            row.append(remaining.pop())
    assert not remaining
    return result


def validate_repair(slots, threatened, neighbors, frozen):
    repaired = repair(slots, threatened, neighbors, frozen)
    assert sorted(v for row in repaired for v in row) == sorted(v for row in slots for v in row)
    for j, row in enumerate(repaired):
        assert len(row) == len(slots[j])
        assert set(slots[j]).intersection(frozen) <= set(row)
        if j in threatened:
            assert set(row).isdisjoint(neighbors)


def repair_checks():
    rng = Random(19)
    adversarial = randomized = 0
    for b in range(1, 7):
        for r in range(1, 5):
            slots = [list(range(j * r, (j + 1) * r)) for j in range(b)]
            vertices = set(range(b * r))
            for mask in range(1 << b):
                threatened = {j for j in range(b) if mask & (1 << j)}
                outside = [v for j in range(b) if j not in threatened for v in slots[j]]
                for frozen in (set(), set(outside), set(outside[::2])):
                    mobile = sorted(vertices - frozen, key=lambda v: (v // r in threatened, v))
                    # Exactly enough nonneighbors, preferentially outside the threatened bins.
                    good = set(mobile[:r * len(threatened)])
                    for frozen_good in (set(), frozen):
                        validate_repair(slots, threatened, vertices - good - frozen_good, frozen)
                        adversarial += 1

    for b in range(3, 11):
        for r in range(1, 8):
            for _ in range(30):
                vertices = list(range(b * r))
                rng.shuffle(vertices)
                slots = [vertices[j:j + r] for j in range(0, len(vertices), r)]
                threatened = set(rng.sample(range(b), rng.randint(0, b)))
                frozen = {v for j in range(b) if j not in threatened for v in slots[j]
                          if rng.randrange(3) == 0}
                mobile = sorted(set(vertices) - frozen)
                need = r * len(threatened)
                good = set(rng.sample(mobile, rng.randint(need, len(mobile))))
                neighbors = set(vertices) - good
                validate_repair(slots, threatened, neighbors, frozen)
                randomized += 1
    rejected = 0
    for neighbors, frozen in (({0, 1, 2, 3}, set()), (set(), {0})):
        try:
            repair([[0, 1], [2, 3]], {0}, neighbors, frozen)
        except ValueError:
            rejected += 1
    assert rejected == 2
    return {"boundary_cases": adversarial, "seeded_cases": randomized,
            "infeasible_inputs_rejected": rejected}


def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        assert 0 <= u < n and 0 <= v < n and u != v
        adj[u].add(v)
        adj[v].add(u)
    return adj


def common_degree(adj, t):
    return max((len(set.intersection(*(adj[v] for v in group)))
                for group in combinations(range(len(adj)), t)), default=0)


def independent_transversal(adj, blocks):
    assert sorted(v for block in blocks for v in block) == list(range(len(adj)))

    def search(remaining):
        if not remaining:
            return ()
        ordered = sorted(remaining, key=len)
        for v in ordered[0]:
            rest = [[w for w in block if w not in adj[v]] for block in ordered[1:]]
            witness = search(rest)
            if witness is not None:
                return (v,) + witness
        return None

    result = search(blocks)
    if result is not None:
        chosen = set(result)
        assert all(len(chosen.intersection(block)) == 1 for block in blocks)
        assert all(chosen.isdisjoint(adj[v]) for v in chosen)
    return result


def completed_graph(edges, blocks):
    n = sum(map(len, blocks))
    assert sorted(v for block in blocks for v in block) == list(range(n))
    adj = adjacency(n, edges)
    for block in blocks:
        for u, v in combinations(block, 2):
            adj[u].add(v)
            adj[v].add(u)
    return adj


def list_coloring(adj, lists, preset=()):
    """Exact search, branching first on a vertex with the fewest legal colors."""
    colors = [None] * len(adj)
    for v, color in preset:
        assert color in lists[v]
        colors[v] = color
    assert all(colors[v] is None or all(colors[w] != colors[v] for w in adj[v])
               for v in range(len(adj)))

    def search():
        best_key = None
        best_vertex = None
        best_colors = ()
        for v, old in enumerate(colors):
            if old is not None:
                continue
            excluded = {colors[w] for w in adj[v]}
            allowed = [c for c in lists[v] if c not in excluded]
            if not allowed:
                return False
            key = (len(allowed), -len(adj[v]), v)
            if best_key is None or key < best_key:
                best_vertex, best_colors, best_key = v, allowed, key
        if best_vertex is None:
            return True
        for c in best_colors:
            colors[best_vertex] = c
            if search():
                return True
        colors[best_vertex] = None
        return False

    if not search():
        return None
    assert all(c in lists[v] and all(colors[w] != c for w in adj[v])
               for v, c in enumerate(colors))
    return colors


def strong_feasible(edges, blocks):
    k = len(blocks[0])
    assert k and all(len(block) == k for block in blocks)
    adj = completed_graph(edges, blocks)
    palette = range(k)
    # Every solution has a global permutation that puts the first block in this order.
    result = list_coloring(adj, [palette] * len(adj), zip(blocks[0], palette))
    if result is not None:
        assert all({result[v] for v in block} == set(palette) for block in blocks)
    return result is not None


def two_block_partitions(k):
    """Every unordered partition of 2k labeled vertices into two equal blocks."""
    vertices = set(range(2 * k))
    for others in combinations(range(1, 2 * k), k - 1):
        first = (0,) + others
        yield [first, sorted(vertices.difference(first))]


def blocks_of(vertices, k):
    assert len(vertices) % k == 0
    return [vertices[i:i + k] for i in range(0, len(vertices), k)]


def star_checks():
    failed_sizes = exact_at_d = strong_at_next = forests = 0
    rng = Random(7)
    for d in range(1, 7):
        edges = [(0, j) for j in range(1, d + 1)]
        assert common_degree(adjacency(d + 1, edges), 2) <= 1
        for j in range(1, d + 1):
            padded = j * ceil(Fraction(d + 1, j))
            vertices = list(range(1, j + 1)) + [0] + list(range(j + 1, padded))
            assert not strong_feasible(edges, blocks_of(vertices, j))
            failed_sizes += 1
        # Canonical padding at d uses two blocks. A single star has an IT
        # in every one of these partitions as soon as d>=2.
        for blocks in two_block_partitions(d):
            adj = adjacency(2 * d, edges)
            assert (independent_transversal(adj, blocks) is not None) == (d >= 2)
            exact_at_d += 1
        k = d + 1
        assert strong_feasible(edges, [list(range(k))])
        # Also exercise all partitions with an extra block of isolated vertices.
        for blocks in two_block_partitions(k):
            assert strong_feasible(edges, blocks)
            assert independent_transversal(adjacency(2 * k, edges), blocks) is not None
            strong_at_next += 1

        leaf_blocks = [list(range(d + i * d, d + (i + 1) * d)) for i in range(d)]
        blocks = [list(range(d))] + leaf_blocks
        edges = [(i, v) for i, block in enumerate(leaf_blocks) for v in block]
        adj = adjacency(d * (d + 1), edges)
        assert common_degree(adj, 2) <= 1
        assert independent_transversal(adj, blocks) is None
        assert not strong_feasible(edges, blocks)
        for _ in range(3):
            vertices = list(range(len(adj)))
            rng.shuffle(vertices)
            assert independent_transversal(adj, blocks_of(vertices, d + 1)) is not None
        forests += 1
    return {"strong_lower_witnesses": failed_sizes, "single_star_IT_partitions_at_d": exact_at_d,
            "extra_padded_partitions_at_d_plus_one": strong_at_next, "star_forests": forests}


def biclique_checks():
    lower = success = 0
    for d in range(1, 6):
        edges = list(product(range(d), range(d, 2 * d)))
        for j in range(1, 2 * d):
            if j <= d:
                n = j * ceil(Fraction(2 * d, j))
                blocks = blocks_of(list(range(n)), j)
            else:
                n = 2 * j
                blocks = [list(range(d)) + list(range(2 * d, d + j)),
                          list(range(d, 2 * d)) + list(range(d + j, n))]
            assert not strong_feasible(edges, blocks)
            it = independent_transversal(adjacency(n, edges), blocks)
            # An independent set can use isolates and vertices of a single side.
            possible = any(all(any(v >= 2 * d or v in side for v in block)
                               for block in blocks)
                           for side in (range(d), range(d, 2 * d)))
            assert (it is not None) == possible
            lower += 1

        k = 2 * d
        assert strong_feasible(edges, [list(range(k))])
        # Two extra-padded blocks covering all splits of the two sides up to symmetry.
        for left_in_first, right_in_first in product(range(d + 1), repeat=2):
            core = list(range(left_in_first)) + list(range(d, d + right_in_first))
            first = core + list(range(k, 2 * k - len(core)))
            second = sorted(set(range(2 * k)) - set(first))
            assert strong_feasible(edges, [first, second])
            assert independent_transversal(adjacency(2 * k, edges), [first, second]) is not None
            success += 1
    return {"strong_lower_witnesses": lower, "extra_padded_splits_at_2d": success}


def incidence_checks():
    # Lines are the seven translates of the difference set {0,1,3} in Z/7Z.
    edges = [(7 + j, (j + shift) % 7) for j in range(7) for shift in (0, 1, 3)]
    adj = adjacency(14, edges)
    assert all(len(row) == 3 for row in adj) and common_degree(adj, 2) == 1
    assert all(len(adj[u].intersection(adj[v])) == 1
               for side in (range(7), range(7, 14)) for u, v in combinations(side, 2))
    rng = Random(71)
    for _ in range(48):
        vertices = list(range(16))
        rng.shuffle(vertices)
        blocks = blocks_of(vertices, 4)
        assert strong_feasible(edges, blocks)
        assert independent_transversal(adjacency(16, edges), blocks) is not None
    return {"degree": 3, "maximum_pair_codegree": 1, "seeded_strong_four_colorings": 48}


def clique_checks():
    tests = 0
    for d in range(2, 6):
        for m in range(1, d + 3):
            cliques = [range(i * (d + 1), (i + 1) * (d + 1)) for i in range(m)]
            edges = [edge for clique in cliques for edge in combinations(clique, 2)]
            blocks = [[clique[j] for clique in cliques] for j in range(d + 1)]
            adj = adjacency((d + 1) * m, edges)
            assert max(len(row.intersection(block)) for row in adj for block in blocks) == 1
            assert (independent_transversal(adj, blocks) is not None) == (m >= d + 1)
            assert strong_feasible(edges, blocks) == (m >= d + 1)
            tests += 1
    return {"aligned_clique_instances": tests}


def list_checks():
    names = [(0, 1, 3), (1, 2, 3), (0, 2, 3)]
    rainbow = sum(all(len({f[i] for i in row}) == 3 for row in names)
                  for f in product(range(3), repeat=4))
    assert rainbow == 0

    # An 8-cycle between two four-vertex blocks. In each block every color
    # is available exactly twice; clique completion adds genuine conflicts.
    d = 16
    blocks = [list(range(4)), list(range(4, 8))]
    edges = [(i, 4 + (i + j) % 4) for i in range(4) for j in (0, 1)]
    lists = [[(8 * (i % 4) + 3 * (i // 4) + j) % 32 for j in range(d)]
             for i in range(8)]
    original = adjacency(8, edges)
    maximum = max(map(len, original))
    multiplicity = max(sum(c in lists[v] for v in block) for c in range(32) for block in blocks)
    assert maximum == 2 and common_degree(original, 2) == 1
    assert multiplicity == 2 and all(len(set(row)) == d for row in lists)
    conflict = completed_graph(edges, blocks)
    direct = list_coloring(conflict, lists)
    assert direct is not None

    choices = [(u, c) for u, row in enumerate(lists) for c in row]
    choice_parts = blocks_of(list(range(len(choices))), d)
    assignment_edges = [(i, j) for i, j in combinations(range(len(choices)), 2)
                        if choices[i][1] == choices[j][1]
                        and choices[j][0] in conflict[choices[i][0]]]
    assignment = adjacency(len(choices), assignment_edges)
    assert max(map(len, assignment)) <= maximum + multiplicity
    assert max(len(row.intersection(part)) for row in assignment for part in choice_parts) == 1
    codeg = common_degree(assignment, 2)
    assert codeg <= common_degree(original, 2) + 2 * multiplicity
    witness = independent_transversal(assignment, choice_parts)
    assert witness is not None
    colors = dict(choices[j] for j in witness)
    assert all(colors[u] in lists[u] and all(colors[v] != colors[u] for v in conflict[u])
               for u in range(len(lists)))
    return {"three_label_maps_tested": 3 ** 4, "rainbow_maps": rainbow,
            "list_length": d, "maximum_block_multiplicity": multiplicity,
            "assignment_pair_codegree": codeg, "valid_assignment_IT": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="-", help="JSON output path, or - for stdout (default)")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with Python assertions enabled")
    summary = {
        "source_bound": source_checks(),
        "localization": hierarchy_checks(),
        "matching_cover": nibble_checks(),
        "repair": repair_checks(),
        "finite_graphs": {"stars": star_checks(), "complete_bipartite": biclique_checks(),
                          "fano_incidence": incidence_checks(), "cliques": clique_checks(),
                          "lists": list_checks()},
        "scope": "Finite examples and exact parameter arithmetic. The existence proofs are analytic.",
        "status": "passed",
    }
    contents = json.dumps(summary, sort_keys=True, indent=2) + "\n"
    if args.output == "-":
        sys.stdout.write(contents)
    else:
        Path(args.output).write_bytes(contents.encode("ascii"))


if __name__ == "__main__":
    main()
