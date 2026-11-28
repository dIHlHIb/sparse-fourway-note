"""Generate complete CV=19 profiles, run the search, and verify any witness."""
import argparse
import os
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile


def read_matrix(archive_path):
    lines=archive_path.read_text().splitlines()
    cells=[(r-1,c-1) for r,c in (map(int,line.split()) for line in lines)]
    m=max(r for r,c in cells)+1
    n=max(c for r,c in cells)+1
    nz=len(cells)
    assert (m, n, nz) == (72, 16, 144) and len(cells) == len(set(cells)) == nz
    by_row = [[c for rr, c in cells if rr == r] for r in range(m)]
    assert all(len(e) == 2 for e in by_row)
    neighbors = [set() for _ in range(n)]
    for u, v in by_row:
        neighbors[u].add(v)
        neighbors[v].add(u)
    assert all(len(ns) == 9 for ns in neighbors)
    return by_row, neighbors


def grid_of(neighbors):
    """Recover a grid from the eight independent sets of size four."""
    fibers = [set(cols) for cols in combinations(range(16), 4)
              if all(y not in neighbors[x] for x, y in combinations(cols, 2))]
    horizontal = [x for x in fibers if x == fibers[0] or x.isdisjoint(fibers[0])]
    vertical = [x for x in fibers if x not in horizontal]
    assert len(horizontal) == len(vertical) == 4
    assert all(len(h & v) == 1 for h, v in product(horizontal, vertical))
    grid = [[next(iter(h & v)) for v in vertical] for h in horizontal]
    assert len(set(sum(grid, []))) == 16
    return grid


def enumerate_profiles(neighbors, cap, cost):
    """Each profile is four (supported columns, whole rows, split touches)."""
    n = len(neighbors)
    m = sum(map(len, neighbors)) // 2
    nz = 2 * m
    adj = [sum(1 << v for v in ns) for ns in neighbors]
    most = [0] * (n + 1)
    inner = [0] * (1 << n)
    for mask in range(1, 1 << n):
        bit = mask & -mask
        rest = mask ^ bit
        inner[mask] = inner[rest] + (adj[bit.bit_length() - 1] & rest).bit_count()
        c = mask.bit_count()
        most[c] = max(most[c], inner[mask])
    loads = range(nz - 3 * cap, cap + 1)
    local = {t: min(c + t - min(t // 2, most[c]) for c in range(1, n + 1) if 9 * c >= t)
             for t in loads}
    lb = min(sum(local[t] for t in ts) - m - n for ts in product(loads, repeat=4) if sum(ts) == nz)
    possible = []
    for t, c in product(loads, range(1, n + 1)):
        if 9 * c < t:
            continue
        for h in range(t % 2, t + 1, 2):
            w = (t - h) // 2
            if w <= most[c] and c + w + h <= local[t] + cost - lb:
                possible.append((c, w, h))
    for profile in combinations_with_replacement(possible, 4):
        if sum(2 * w + h for _, w, h in profile) != nz:
            continue
        if sum(c + w + h for c, w, h in profile) - m - n != cost:
            continue
        touches = [h for _, _, h in profile]
        if 2 * max(touches) <= sum(touches):
            yield profile


def grade(lines, edges, cap):
    entries = [tuple(map(int, line.split())) for line in lines]
    assert Counter((r - 1, c - 1) for r, c, _ in entries) == Counter(
        (r, c) for r, edge in enumerate(edges) for c in edge)
    loads = Counter(p for _, _, p in entries)
    assert set(loads) == set(range(1, 5)) and max(loads.values()) <= cap
    row_parts = {(r, p) for r, _, p in entries}
    col_parts = {(c, p) for _, c, p in entries}
    return len(row_parts) + len(col_parts) - 72 - 16, sorted(loads.values())


def profile_of(lines):
    row_owners = defaultdict(set)
    col_supports = defaultdict(set)
    for line in lines:
        r, c, p = map(int, line.split())
        row_owners[r].add(p)
        col_supports[p].add(c)
    return tuple((len(col_supports[p]), sum(qs == {p} for qs in row_owners.values()),
                  sum(len(qs) == 2 and p in qs for qs in row_owners.values()))
                 for p in range(1, 5))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds', type=float, default=8.0)
    parser.add_argument('--group', type=int, choices=range(1, 10), help='Search one support-size group')
    parser.add_argument('--positive-control', action='store_true', help='Search a known feasible CV=20 profile')
    parser.add_argument('--binary', type=Path, help='Use a previously compiled C++20 executable')
    parser.add_argument('--emit-input', action='store_true', help='Emit the complete search input and stop')
    parser.add_argument('--matrix', required=True, type=Path)
    parser.add_argument('--witness', required=True, type=Path)
    args = parser.parse_args()
    if args.positive_control and args.group:
        parser.error('--positive-control and --group cannot be combined')
    base = Path(__file__).resolve().parent
    edges, neighbors = read_matrix(args.matrix)
    grid = grid_of(neighbors)
    cap = 103 * ((2 * len(edges) + 3) // 4) // 100
    if args.positive_control:
        control = args.witness.read_text().splitlines()
        cost, _ = grade(control, edges, cap)
        assert cost == 20
        profiles = [profile_of(control)]
    else:
        cost = 19
        profiles = list(enumerate_profiles(neighbors, cap, cost))
        assert len(profiles) == 50
    search_input = '\n'.join(' '.join(map(str, x)) for x in (
        (cap, cost), *edges, *grid, (len(profiles),),
        *(sum((list(x) for x in prof), []) for prof in profiles))) + '\n'
    if args.emit_input:
        print(search_input, end='')
        return 0
    with tempfile.TemporaryDirectory(prefix='ch4-support-') as workdir:
        binary = args.binary.resolve() if args.binary else Path(workdir) / 'search'
        if args.binary is None:
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-std=c++20', '-O3', str(base / 'sparse_support_exact.cpp'),
                            '-o', str(binary)], check=True)
        result = subprocess.run([str(binary), str(args.seconds), str(args.group or 0)],
                                input=search_input, text=True, stdout=subprocess.PIPE)
    if result.returncode:
        return result.returncode
    status, *witness = result.stdout.splitlines()
    if status == 'FOUND':
        actual_cost, loads = grade(witness, edges, cap)
        assert actual_cost <= cost
        print('Verified CV', actual_cost, 'loads', loads, file=sys.stderr)
        print('\n'.join(witness))
    elif args.positive_control:
        raise AssertionError('The known feasible profile was incorrectly rejected')
    elif args.group:
        assert status == 'NO ASSIGNMENT IN GROUP' and not witness
        sizes = sorted({tuple(sorted(c for c, _, _ in p)) for p in profiles})
        print('No assignment with CV 19 and support sizes', sizes[args.group - 1])
    else:
        assert status == 'NO ASSIGNMENT' and not witness
        print('No assignment with CV 19 in any of the 50 necessary profiles.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
