"""Independent checks and optional replays for the order-14 result.

Run with Python 3.10+ from a directory containing this release. Audit mode
uses only Python. Other modes build the reviewed C++ sources using GNU g++.
"""
import argparse
import subprocess
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
PEGG_XY = ((0, 0), (13, 0), (6, 3), (7, 3), (3, 6), (10, 6),
           (3, 7), (10, 7), (6, 10), (7, 10), (0, 13), (13, 13))
PEGG = tuple(x + 14*y for x, y in PEGG_XY)
SOURCES = {'A': 'endpoint.cpp', 'B': 'orbits.cpp'}
TOTALS = {'A10': 130203676, 'A11': 5434080552, 'B11': 5732474315}
# Aichholzer, Eppstein and Hainzl, arXiv:2203.13170v1, Table 1.
# Side -> minimum, number of sets, number of orbits.
TABLE = {3: (4, 5, 2), 4: (4, 2, 2), 5: (6, 152, 26), 6: (6, 8, 2),
         7: (8, 4136, 573), 8: (8, 228, 44), 9: (8, 11, 3),
         10: (8, 4, 1), 11: (10, 108, 19), 12: (10, 12, 2)}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def rejected(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise ValueError(f'{function.__name__} accepted an invalid case')


def manifest():
    names = [*SOURCES.values(), *(s + '.txt' for s in TOTALS), 'ledger.csv',
             'pegg.csv', 'roots.csv', 'verify.py', 'README.md', 'PROOF.md']
    expected = ''.join(f'{sha256((HERE / s).read_bytes()).hexdigest()}  {s}\n'
                       for s in sorted(names))
    require((HERE / 'SHA256SUMS').read_bytes() == expected.encode(), 'manifest mismatch')


def witness(n, points):
    """Identify every covering pair by determinant, independently of the line index."""
    require(len(points) == len(set(points)) and
            all(type(p) is int and 0 <= p < n*n for p in points), 'bad point list')
    covers = {p: [] for p in range(n*n) if p not in points}
    for a, b in combinations(sorted(points), 2):
        x, y = a % n, a // n
        for p in range(n*n):
            if p == a or p == b:
                continue
            if (b % n - x)*(p // n - y) == (b // n - y)*(p % n - x):
                require(p in covers, 'collinear triple')
                covers[p].append((a, b))
    require(all(covers.values()), 'extendible set')
    return covers


def check_pegg():
    covers = witness(14, PEGG)
    require(Counter(map(len, covers.values())) == {1: 100, 2: 60, 3: 24}, 'multiplicity')
    require(covers[17] == [(87, 101)], 'line extension at (3,1)')
    # Along a lattice line the point IDs vary strictly monotonically.
    require(sum(not any(a < p < b for a, b in pairs)
                for p, pairs in covers.items()) == 64, 'segments only')
    rows = 'site,x,y,a,b,multiplicity\n'
    for p, pairs in covers.items():
        a, b = pairs[0]
        rows += f'{p},{p%14},{p//14},{a},{b},{len(pairs)}\n'
    require((HERE / 'pegg.csv').read_bytes() == rows.encode(), 'coverage file')
    for bad in [PEGG + (1,), PEGG + (195,), PEGG + (196,), PEGG + (-1,)]:
        rejected(witness, 14, bad)
    for p in PEGG:
        rejected(witness, 14, tuple(q for q in PEGG if q != p))
    print('Pegg: legal, 184 holes covered. Multiplicities 100, 60, 24. All deletions fail.')


class Grid:
    def __init__(self, n):
        self.n = n
        self.ids = range(n*n)
        # Choose an origin corner and an adjacent corner for the positive x axis.
        self.group = []
        for x, y, swap in product((0, n-1), (0, n-1), (False, True)):
            perm = []
            for p in self.ids:
                u, v = (p // n, p % n) if swap else (p % n, p // n)
                perm.append(abs(x-u) + n*abs(y-v))
            self.group.append(tuple(perm))
        require(len(set(self.group)) == 8, 'square group')
        lines = defaultdict(set)
        for p, q in combinations(self.ids, 2):
            # Primitive normal (a,b) points right, or down for a horizontal line.
            a, b = q // n - p // n, p % n - q % n
            d = gcd(a, b) if a else b
            a, b = a // d, b // d
            lines[a, b, a*(p % n) + b*(p // n)].update((p, q))
        self.incident = [[] for p in self.ids]
        self.line = {}
        self.orbit = {}
        for (a, b, c), sites in lines.items():
            require(sites == {p for p in self.ids if a*(p % n)+b*(p // n) == c},
                    'incomplete line')
            for p in sites:
                self.incident[p].append(len(sites))
            mask = sum(1 << p for p in sites)
            for pair in combinations(sorted(sites), 2):
                require(pair not in self.line, 'ambiguous secant')
                self.line[pair] = mask
                self.orbit[pair] = (len(sites), *min(self.images(pair)))
        require(len(self.line) == n*n*(n*n-1)//2, 'missing pairs')
        self.roots = sorted(set(self.orbit.values()), key=lambda k: self.rank(k, 'A'))
        for root in self.roots:
            for pair in self.images(root[1:]):
                require(self.orbit[pair] == root, 'orbit mismatch')

    def images(self, points):
        return {tuple(sorted(g[p] for p in points)) for g in self.group}

    def rank(self, root, mode):
        length, a, b = root
        if mode == 'A':
            return -length, a, b
        n = self.n
        d = -1
        for u, v in ((a % n, b % n), (a // n, b // n)):
            if u == v:
                d = min(u, n-1-u)
        return -length, -d, -b, -a

    def winning(self, points, mode):
        return min((self.orbit[t] for t in combinations(sorted(points), 2)),
                   key=lambda k: self.rank(k, mode))

    def budget(self, m, cap):
        best = [sum(sorted([v-2 for v in row if v <= cap], reverse=True)[:m-1])
                for row in self.incident]
        return m + sum(sorted(best, reverse=True)[:m]) // 2


def geometry(grid):
    roots = [k for k in grid.roots if k[0] >= 7]
    require(len(roots) == 741 and len(grid.line) == 19110, 'wrong dimensions')
    require([sum(k[0] == t for k in roots) for t in range(7, 15)] ==
            [180, 16, 20, 25, 30, 36, 42, 392], 'orbit counts')
    rows = 'length,first,second\n' + ''.join(f'{l},{a},{b}\n' for l, a, b in roots)
    require((HERE / 'roots.csv').read_bytes() == rows.encode(), 'seed list')
    require(max(sum(l >= 6 for l in row) for row in grid.incident) <= 8,
            'long-line incidence count')
    limits = []
    for m, d, before, after in [(8, 13, 184, 252), (9, 10, 183, 200),
                                (10, 8, 189, 199), (11, 6, 174, 220)]:
        require((grid.budget(m, d), grid.budget(m, d+1)) == (before, after),
                'endpoint budget')
        limits.append(d + 1)
        print(f'Size {m}: longest line >= {d+1}, {sum(k[0]>d for k in roots)} seeds.')
    for mode, i in [('A', 12), ('B', 355)]:
        key = grid.winning(PEGG, mode)
        require(key == roots[i] and set(key[1:]) <= set(PEGG), 'Pegg seed')
        require(sum(grid.orbit[t] == key for t in combinations(sorted(PEGG), 2)) >= 2,
                'expected tied pairs')
    return roots, limits


def parse(row, index, root, mode, cap, n):
    nums = [int(x) for x in row.split()]
    require(row == (' '.join(map(str, nums)) + '\n').encode() and
            all(0 <= x < 2**64 for x in nums), 'malformed row')
    width = cap-1
    start = 5 + width + (2 if mode == 'A' else 0)
    require(len(nums) >= start+width and nums[:6] == [index, *root, cap, 1],
            f'wrong fields or seed {index}')
    counts, wins, points = nums[5:5+width], nums[start:start+width], nums[start+width:]
    for d, count in enumerate(counts, 2):
        require(wins[d-2] <= count, 'too many successes')
        if d < cap:
            require(counts[d-1] <= (count-wins[d-2])*(n*n-d), 'impossible node count')
    if mode == 'A':
        stops, trims = nums[start-2:start]
        require(stops <= sum(counts) and trims <= n*n*sum(counts), 'impossible cuts')
    if any(wins):
        require(2 <= len(points) <= cap and wins[len(points)-2] > 0 and
                set(root[1:]) <= set(points), 'bad positive row')
        witness(n, points)
    else:
        require(not points, 'trailing fields')
    return counts, wins, points


def negative(data, roots, mode, cap):
    rows = data.splitlines(keepends=True)
    require(len(rows) == len(roots), 'missing or extra seed')
    totals = []
    for i, row in enumerate(rows):
        visits, wins, _ = parse(row, i, roots[i], mode, cap, 14)
        require(not any(wins), f'success at seed {i}')
        totals.append(sum(visits))
    return totals


def match(actual, expected):
    require(actual == expected, 'replay differs from reference')


def corruptions(rows, roots, mode, cap):
    # Exercise the parser independently of the checksums.
    def changed(col, replacement):
        fields = rows[0].split()
        fields[col] = replacement
        return b' '.join(fields) + b'\n' + b''.join(rows[1:])
    for bad in [b''.join(rows[1:]), rows[1] + b''.join(rows[1:]),
                changed(1, b'12'), changed(6, b'bad'), changed(5, b'0'),
                changed(-1, b'1'), b''.join(rows)[:-1]]:
        rejected(negative, bad, roots, mode, cap)
    # A plausible false visit count can pass structural tests. Replay must catch it.
    false = changed(6, str(int(rows[0].split()[6]) + 1).encode())
    negative(false, roots, mode, cap)
    rejected(match, false, b''.join(rows))


def audit(grid):
    check_pegg()
    roots, limits = geometry(grid)
    logs, totals = {}, {}
    for name, total in TOTALS.items():
        data = (HERE / (name + '.txt')).read_bytes()
        logs[name] = data.splitlines(keepends=True)
        mode, cap = name[0], int(name[1:])
        totals[name] = negative(data, roots, mode, cap)
        corruptions(logs[name], roots, mode, cap)
        require(sum(totals[name]) == total, 'visit total')
        print(f'{name}: 741 negative rows, {total:,} visits. Corruption tests passed.')
    order = sorted(roots, key=lambda k: grid.rank(k, 'B'))
    ledger = 'id,length,a,b,B_order,m8,m9,m10,m11,A10_nodes,A11_nodes,B11_nodes\n'
    for i, k in enumerate(roots):
        status = ['excluded' if k[0] >= t else 'cutoff' for t in limits]
        row = [i, *k, order.index(k), *status, *(totals[s][i] for s in TOTALS)]
        ledger += ','.join(map(str, row)) + '\n'
    require((HERE / 'ledger.csv').read_bytes() == ledger.encode(), 'ledger mismatch')
    manifest()
    print('Audit passed. No exhaustive replay in the audit step.', flush=True)
    return logs


def build(tmp, mode, scalar=False, trace=False):
    src = HERE / SOURCES[mode]
    args = ['g++', '-std=c++17']
    if mode == 'A' and scalar:
        args.extend(['-O2', '-march=x86-64-v3'])
    else:
        args.extend(['-O3', '-march=native'])
    if mode == 'A':
        args.append('-fno-tree-slp-vectorize')
        if scalar:
            args.append('-DSCALAR')
    else:
        args.append('-mprefer-vector-width=512')
    if trace:
        # Table 1 needs ALL solutions. The normal programs print only the first
        # witness per seed. Add just an output statement to temporary copies.
        if mode == 'A':
            tag = '++wins[k];'
            emit = 'for(int h=0;h<k;++h) std::cerr<<pick[h]<<" ";'
        else:
            tag = '++full[k];'
            emit = 'for(int h=0;h<N;++h) if(selected[h]) std::cerr<<h<<" ";'
        original = src.read_text()
        require(original.count(tag) == 1, 'trace hook')
        src = tmp / src.name
        src.write_text(original.replace(tag, tag + emit + 'std::cerr<<std::endl;'))
    exe = tmp / (mode + ('-trace' if trace else ''))
    subprocess.run([*args, src, '-o', exe], check=True)
    return exe


def launch(exe, *args, query=None, trace=False):
    result = subprocess.run([exe, *map(str, args)], input=query, capture_output=True, check=True)
    if trace:
        return result.stdout.splitlines(keepends=True), result.stderr.splitlines()
    require(not result.stderr, 'unexpected stderr')
    return result.stdout


def direct(g, cap):
    """Exhaust small boards without the search cutoffs or a symmetry restriction."""
    winners = []
    for size in range(2, cap+1):
        for s in combinations(g.ids, size):
            chosen = sum(1 << p for p in s)
            occupied = chosen
            for pair in combinations(s, 2):
                line = g.line[pair]
                if (line & chosen).bit_count() > 2:
                    break
                occupied |= line
            else:
                if occupied.bit_count() == g.n*g.n:
                    winners.append(s)
    return winners


def controls(exes, grid):
    for n, cap in [(3, 5), (4, 5), (5, 6)]:
        g = Grid(n)
        solutions = direct(g, cap)
        require(len(solutions) == {3: 21, 4: 10, 5: 152}[n], 'small board')
        for mode, exe in exes.items():
            expected = Counter()
            for points in solutions:
                root = g.winning(points, mode)
                if set(root[1:]) <= set(points):
                    expected[root, len(points)] += 1
            rows = launch(exe, n, cap, 0, len(g.roots)-1).splitlines(keepends=True)
            require(len(rows) == len(g.roots), 'incomplete small-board search')
            for i, root in enumerate(g.roots):
                _, wins, example = parse(rows[i], i, root, mode, cap, n)
                require(wins == [expected[root, m] for m in range(2, cap+1)], 'control counts')
                if example:
                    require(g.winning(example, mode) == root, 'wrong winning orbit')
        print(f'Order {n}: both programs match direct enumeration through {cap}.')
    for mode, exe in exes.items():
        i = {'A': 12, 'B': 355}[mode]
        root = grid.roots[i]
        for cap in (11, 12):
            query = ' '.join(map(str, [cap, *root[1:], *PEGG, -1])) + '\n'
            row = launch(exe, 14, query=query.encode())
            _, wins, example = parse(row, i, root, mode, cap, 14)
            require(wins == [0]*(cap-2) + [int(cap == 12)], 'Pegg control')
            if cap == 12:
                require(set(example) == set(PEGG), 'unexpected Pegg witness')
    print('Order 14, restricted to Pegg sites: no hit through 11 and one at 12 for each search.')


def table(exes):
    for n, (cap, count, classes) in TABLE.items():
        g = Grid(n)
        answers = []
        for mode, exe in exes.items():
            rows, trace = launch(exe, n, cap, 0, len(g.roots)-1, trace=True)
            require(len(rows) == len(g.roots), 'incomplete table run')
            expanded, reps = set(), set()
            hits = iter(trace)
            for i, root in enumerate(g.roots):
                _, wins, _ = parse(rows[i], i, root, mode, cap, n)
                require(not any(wins[:-1]), 'smaller example')
                for _ in range(wins[-1]):
                    points = tuple(map(int, next(hits, b'').split()))
                    require(len(points) == cap and set(root[1:]) <= set(points)
                            and g.winning(points, mode) == root, 'trace witness')
                    images = g.images(points)
                    expanded.update(images)
                    reps.add(min(images))
            require(next(hits, None) is None, 'unexpected trace')
            require((len(expanded), len(reps)) == (count, classes), 'Table 1 mismatch')
            for rep in reps:
                witness(n, rep)
            answers.append(reps)
        require(answers[0] == answers[1], 'different representatives')
        print(f'Order {n}: minimum {cap}, {count} sets, {classes} classes.', flush=True)


def replay(exe, name, logs, first, last, jobs):
    intervals = [(i, i) for i in range(first, min(last+1, 392))]
    intervals += [(i, min(i+24, last)) for i in range(max(first, 392), last+1, 25)]

    def block(lo, hi):
        actual = launch(exe, 14, int(name[1:]), lo, hi)
        expected = b''.join(logs[name][lo:hi+1])
        try:
            match(actual, expected)
        except ValueError as exc:
            raise ValueError(f'{name}: disagreement within IDs {lo}..{hi}') from exc
        return hi-lo+1

    done = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for task in as_completed([pool.submit(block, lo, hi) for lo, hi in intervals]):
            size = task.result()
            if (done+size)//25 > done//25:
                print(f'{name}: {done+size} rows matched', flush=True)
            done += size
    require(done == last-first+1, 'incomplete replay')
    label = 'complete' if done == 741 else 'partial'
    print(f'{name}: {label} replay matched IDs {first} through {last}.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['audit', 'controls', 'table', *TOTALS, 'full'])
    parser.add_argument('--first', type=int, default=0)
    parser.add_argument('--last', type=int, default=740)
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--scalar', action='store_true', help='use scalar popcount path in A')
    args = parser.parse_args()
    require(0 <= args.first <= args.last <= 740 and args.jobs > 0, 'bad range or jobs')
    if args.mode not in TOTALS:
        require((args.first, args.last) == (0, 740), 'ranges apply to single ledgers only')
    grid = Grid(14)
    logs = audit(grid)
    if args.mode == 'audit':
        return
    with tempfile.TemporaryDirectory() as tmp:
        if args.mode in ('table', 'full'):
            table({m: build(Path(tmp), m, args.scalar, trace=True) for m in 'AB'})
            if args.mode == 'table':
                return
        modes = args.mode[0] if args.mode in TOTALS else 'AB'
        exes = {m: build(Path(tmp), m, args.scalar) for m in modes}
        if args.mode in ('controls', 'full'):
            controls(exes, grid)
            if args.mode == 'controls':
                return
        for name in (TOTALS if args.mode == 'full' else [args.mode]):
            replay(exes[name[0]], name, logs, args.first, args.last, args.jobs)


if __name__ == '__main__':
    main()
