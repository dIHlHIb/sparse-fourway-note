"""Independent certificate checker for 19 <= optimum(ch4-4-b1, k=4) <= 20."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import sys

cells = [(r-1,c-1) for r,c in (map(int,line.split()) for line in Path(sys.argv[1]).read_text().splitlines())]
rows=max(r for r,c in cells)+1
n=max(c for r,c in cells)+1
nz=len(cells)
assert (rows, n, nz) == (72, 16, 144)
assert len(cells) == len(set(cells)) == nz
row_columns = [[c for rr, c in cells if rr == r] for r in range(rows)]
assert all(len(row) == 2 for row in row_columns)
edges = {tuple(sorted(row)) for row in row_columns}
assert len(edges) == rows
vertices = set(range(n))
neighbors = {v: {j if i == v else i for i, j in edges if v in (i, j)} for v in vertices}
assert all(len(ns) == 9 for ns in neighbors.values())
assert all(len(vertices - neighbors[u] - neighbors[v] - {u, v}) <= 2
           for u, v in combinations(vertices, 2))
cap = 103 * ((nz + 3) // 4) // 100

# A block with c supported columns and t nonzeros can own at most this many rows whole.
most = [0] * (n + 1)
masks = [sum(1 << j for j in neighbors[i]) for i in range(n)]
internal = [0] * (1 << n)
for mask in range(1, 1 << n):
    bit = mask & -mask
    rest = mask ^ bit
    internal[mask] = internal[rest] + (masks[bit.bit_length() - 1] & rest).bit_count()
    count = mask.bit_count()
    most[count] = max(most[count], internal[mask])

# Profile (t,c,h) records entries, supported columns, and split rows incident to a block.
# It touches (t+h)/2 rows, because every whole row contributes two entries. Its
# incidence cost is c+(t+h)/2, and the total communication cost subtracts rows+n.
loads = range(nz - 3 * cap, cap + 1)
local = {t: min(c + t - min(t // 2, most[c]) for c in range(1, n + 1) if 9 * c >= t)
         for t in loads}
bare_lower = min(sum(local[t] for t in ts) - rows - n
                 for ts in product(loads, repeat=4) if sum(ts) == nz)
assert bare_lower == 16
budget = 18
profiles = []
for t, c in product(loads, range(1, n + 1)):
    if 9 * c < t:
        continue
    for h in range(t % 2, t + 1, 2):
        cost = c + (t + h) // 2
        if (t - h) // 2 <= most[c] and cost <= local[t] + budget - bare_lower:
            profiles.append((t, c, h, cost))

# Among disjoint column sets of sizes a,b, force at least this many graph edges.
@cache
def min_cross(a, b):
    assert a + b <= n
    if a == 0 or b == 0:
        return 0
    if a > b:
        return min_cross(b, a)
    return min(sum(sorted(len(neighbors[v] & selected) for v in vertices - selected)[:b])
               for cols in combinations(vertices, a) for selected in [set(cols)])


parts = range(4)
type_pairs = [(0, i, j, k) for i in (1, 2, 3) for j, k in [sorted({1, 2, 3} - {i})]]


def pair_counts(degrees):
    """Enumerate counts of vertices in complementary types 01/23, 02/13, 03/12."""
    for x, y in product(range(degrees[0] + 1), repeat=2):
        z = degrees[0] - x - y
        if z < 0:
            continue
        counts = tuple((s, s - (degrees[i] + degrees[j] - degrees[k] - degrees[l]) // 2)
                       for s, (i, j, k, l) in zip((x, y, z), type_pairs))
        if all(b >= 0 for _, b in counts):
            yield counts


survivors = []
for pp in combinations_with_replacement(profiles, 4):
    ts, cs, hs, costs = zip(*pp)
    if sum(ts) != nz or sum(costs) - rows - n > budget:
        continue
    split = sum(hs) // 2
    if max(hs) > split:
        continue
    # Single-part columns have at least max(0,10-c) edges to other parts.
    # Count mandatory split incidences on those columns. When they are in
    # different parts an edge can be counted twice, once per endpoint.
    deficits = tuple(max(0, 10 - c) for c in cs)
    singleton_choices = [(range(h // d + 1) if d else range(2)) for h, d in zip(hs, deficits)]
    # For the only d=0 profiles, S=0 and c=10. Two singletons there would
    # have at least six common non-neighbors outside that part, which is impossible.
    if 0 in deficits:
        assert split == 0 and cs.count(10) == 1 and max(cs) == 10
    for singletons in product(*singleton_choices):
        singleton_total = sum(singletons)
        singleton_split = max(0, sum(s * d for s, d in zip(singletons, deficits))
                              - sum(x * y for x, y in combinations(singletons, 2)))
        if singleton_split > split:
            continue
        excess = sum(cs) - 2 * n + singleton_total
        for quads in range(excess // 2 + 1):
            triples = excess - 2 * quads
            pairs = n - singleton_total - quads - triples
            if pairs < 0:
                continue
            for omitted in combinations_with_replacement(parts, triples):
                degrees = [cs[i] - singletons[i] - quads - triples + omitted.count(i) for i in parts]
                if min(degrees) < 0 or sum(degrees) != 2 * pairs:
                    continue
                for counts in pair_counts(degrees):
                    # Edges crossing complementary types must split too, and
                    # are different edges from those incident to singletons.
                    if singleton_split + sum(min_cross(a, b) for a, b in counts) <= split:
                        survivors.append((pp, singletons, quads, omitted, counts))

assert survivors
# Only the special zero-split case remains after the incidence checks.
for pp, singletons, quads, omitted, counts in survivors:
    ts, cs, hs, _ = zip(*pp)
    assert sorted(cs) == [8, 8, 8, 10] and sum(hs) == 0
    p = cs.index(10)
    assert singletons[p] == sum(singletons) == 1
    assert quads == 0 and len(omitted) == 3
    assert all(a + b == 4 and min(a, b) >= 1 for a, b in counts)
    # A singleton u in p forces exactly N(u) into its remaining 9 slots. For
    # each pair of complementary two-colour types, the group whose type has p
    # is in N(u); the other is outside N(u) and is disjoint from {u}.
    for u in vertices:
        inside = neighbors[u]
        outside = vertices - inside - {u}
        assert all(len(outside - neighbors[v]) <= 2 for v in inside)
        assert all(len(inside - neighbors[v] - neighbors[w]) <= 1
                   for v, w in combinations(outside, 2))
        # Thus no inside/outside split of (1,3) or (2,2) is edge-free. Each
        # complementary pair has (3,1). The inside group of 3 is independent.
        for v in outside:
            inside_non_neighbors = inside - neighbors[v]
            assert len(inside_non_neighbors) <= 3
            if len(inside_non_neighbors) == 3:
                assert not any(w in neighbors[t] for t, w in combinations(inside_non_neighbors, 2))
        inside_edges = sum(len(neighbors[v] & inside) for v in inside) // 2
        # Every edge between inside groups has p as its only possible owner.
        # All edges incident to u are forced to p as well.
        assert inside_edges + len(inside) > ts[p] // 2

print('Excluded every communication volume through 18.')
