# Second program for "The number of reachable chip configurations is eventually a quasipolynomial".
# It shares no code with verify.py and counts in another way: it does not play the game. For every configuration it
# solves a system of linear equations, which says how often every vertex has to fire, and then decides with the
# algorithm of Hujter, Kiss and Tothmeresz (arXiv 1507.03209, Theorem 11) whether this can be done by legal moves.
# Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
import cmath
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb
from os.path import abspath, dirname, join


def demand(condition, *what):
    if not condition:
        print('ERROR:', *what)
        sys.exit(1)


class Graph:
    def __init__(self, n, edges):
        self.n, self.edges = n, [tuple(e) for e in edges]
        self.near = [Counter() for _ in range(n)]
        for v, w in self.edges:
            self.near[v][w] += 1
            self.near[w][v] += 1
        self.deg = [sum(x.values()) for x in self.near]
        # determinant and inverse of the Laplacian matrix without row and column 0, by Gauss and Jordan
        m = [[Fr(self.deg[v] if v == w else -self.near[v][w]) for w in range(1, n)] + [Fr(v == w) for w in range(1, n)]
             for v in range(1, n)]
        trees = Fr(1)
        for i in range(n - 1):
            k = next(k for k in range(i, n - 1) if m[k][i] != 0)
            if k > i:
                m[i], m[k] = m[k], [-x for x in m[i]]
            trees *= m[i][i]
            m[i] = [x / m[i][i] for x in m[i]]
            for k in range(n - 1):
                if k != i:
                    m[k] = [x - m[k][i] * y for x, y in zip(m[k], m[i])]
        self.inverse = [row[n - 1:] for row in m]
        self.trees = int(trees)
        self.whole = [[int(self.trees * x) for x in row] for row in self.inverse]
        # connected sets S with 2 <= |S| <= n-1 and the bound 2e(S) - |S| of Lemma 2.2(b)
        self.sets = []
        for k in range(2, n):
            for S in combinations(range(n), k):
                inner = [e for e in self.edges if e[0] in S and e[1] in S]
                part = {S[0]}
                while True:
                    more = part | {w for e in inner for w in e if e[0] in part or e[1] in part}
                    if more == part:
                        break
                    part = more
                if len(part) == k:
                    self.sets.append((S, 2 * len(inner) - k))

    def firing_vector(self, t):
        # how often every vertex fires on the way from all chips on vertex 0 to t, smallest entry 0; None if impossible
        x = [0]
        for row in self.whole:
            y = -sum(p * q for p, q in zip(row, t[1:]))
            if y % self.trees:
                return None
            x.append(y // self.trees)
        low = min(x)
        return [y - low for y in x]

    def fires(self, s, S):
        # can every vertex of S fire exactly once, in some order, from s?
        s, S = list(s), set(S)
        while S:
            v = next((v for v in S if s[v] >= self.deg[v]), None)
            if v is None:
                return False
            S.remove(v)
            s[v] -= self.deg[v]
            for w, k in self.near[v].items():
                s[w] += k
        return True

    def reachable(self, c, x):
        # fire the sets {x >= h} for h = max(x), ..., 2, 1; only the last use of each set has to be tested
        for below in sorted(set(x))[:-1]:
            y = [max(0, k - below - 1) for k in x]
            s = [(c if v == 0 else 0) - self.deg[v] * y[v] + sum(k * y[w] for w, k in self.near[v].items()) for v in range(self.n)]
            if not self.fires(s, [v for v in range(self.n) if x[v] > below]):
                return False
        return True

    def count(self, c):
        # numbers of reachable and of debt-reachable configurations with c chips; also tests Lemma 2.2(b)
        good = every = 0
        for t in configurations(self.n, c):
            x = self.firing_vector(t)
            if x is None:
                continue
            every += 1
            if self.reachable(c, x):
                good += 1
            else:
                demand(any(sum(t[v] for v in S) <= bound and all(x[v] for v in S) for S, bound in self.sets), 'Lemma 2.2(b)', self.edges, t)
        return good, every


def configurations(n, c):
    if n == 1:
        yield (c,)
    else:
        for k in range(c + 1):
            for rest in configurations(n - 1, c - k):
                yield (k,) + rest


def value(line, c):
    return Fr(sum(row[c % len(row)] * c ** k for k, row in enumerate(line['q'])), line['scale'])


data = json.load(open(join(dirname(abspath(__file__)), 'quasipolynomials.json')))

# 1. R(c) = q(c) from c0 on for the graphs in the file, and the error term of Proposition 3.1
done = 0
for line in data:
    n, G = line['n'], Graph(line['n'], line['edges'])
    demand(G.trees == line['trees'], 'spanning trees', line)
    if n > 5:
        continue
    for c in range(line['c0'], 29) if n < 5 else range(line['c0'], line['c0'] + 3):
        good, every = G.count(c)
        demand(good == value(line, c), 'R(c) is not q(c)', c, line)
        if n >= 3:
            demand(every - good <= comb(n, 2) * (2 * len(G.edges)) ** 2 * (c + 1) ** (n - 3), 'too many unreachable configurations', line)
        done += 1
    if n >= 3:                 # q(c) - binom(c+n-1, n-1)/trees has degree at most n-3 on every residue class
        for r in range(line['period']):
            f = [value(line, m) - Fr(comb(m + n - 1, n - 1), G.trees) for m in range(r, r + n * line['period'], line['period'])]
            for _ in range(n - 2):
                f = [y - x for x, y in zip(f, f[1:])]
            demand(not any(f), 'Proposition 3.1', line)
print('1. counting without playing the game gives q(c) in', done, 'cases')

# 2. Graphs with parallel edges. If the second difference with step p of R is p^2/trees from some c on, then R is a quasipolynomial
#    of degree 2 from there on, with the leading coefficient 1/(2 trees).
for m in range(1, 8):
    G = Graph(2, [(0, 1)] * m)
    demand(all(G.count(c)[0] == c // m + 1 for c in range(60)), 'two vertices', m)
found = []
for a, b, d in ((2, 1, 0), (1, 2, 0), (2, 2, 0), (2, 0, 1), (1, 0, 2), (2, 1, 1), (1, 1, 2), (2, 2, 1), (3, 1, 0), (3, 1, 1)):
    G, top = Graph(3, [(0, 1)] * a + [(0, 2)] * b + [(1, 2)] * d), 60
    R = [G.count(c)[0] for c in range(top)]
    for p in range(1, 25):
        c = top - 2 * p
        while c > 0 and (R[c - 1 + 2 * p] - 2 * R[c - 1 + p] + R[c - 1]) * G.trees == p * p:
            c -= 1
        if top - 2 * p - c >= 12:
            break
    else:
        demand(False, 'no quasipolynomial found', a, b, d)
    found.append('%d%d%d %d %d %d' % (a, b, d, G.trees, c, p))
print('2. three vertices, number of edges 01, 02, 12, spanning trees, c0, period: ' + ', '.join(found))

# 3. The generating function of the debt-reachable configurations in the proof of Proposition 3.1, in floating point arithmetic
for n, edges in ((3, [(0, 1), (1, 2), (0, 2)]), (3, [(0, 1), (0, 1), (1, 2)]), (4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
                 (4, [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)]), (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])):
    G = Graph(n, edges)
    angles = {(Fr(0),) * (n - 1)}
    while True:
        more = angles | {tuple((x + G.inverse[i][k]) % 1 for i, x in enumerate(y)) for y in angles for k in range(n - 1)}
        if more == angles:
            break
        angles = more
    demand(len(angles) == G.trees, 'number of homomorphisms')
    total = [0] * 19
    for y in angles:
        if len(set(edges)) == len(edges) and any(y):
            demand(max(Counter((Fr(0),) + y).values()) <= n - 2, 'equal values of chi')
        s = [1] + [0] * 18
        for z in [1] + [cmath.exp(2j * cmath.pi * float(x)) for x in y]:
            for c in range(1, 19):
                s[c] += z * s[c - 1]
        total = [p + q for p, q in zip(total, s)]
    demand(all(abs(total[c] / G.trees - G.count(c)[1]) < 1e-6 for c in range(19)), 'generating function', edges)
print('3. the series in the proof of Proposition 3.1 gives the numbers of debt-reachable configurations')


# 4. Proposition 4.1: the rational function (4.2) is put together from its parts, as in the proof, with whole numbers.
def times(f, g):
    r = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(g):
                r[i + j] += x * y
    return r


def one_minus(steps):          # product of 1 - X^k
    r = [1]
    for k in steps:
        r = times(r, [1] + [0] * (k - 1) + [-1])
    return r


def gaps(types):               # last positions j of all gaps
    zeros = [i for i, x in enumerate(types) if x == 0]
    return [j for i, j in zip(zeros, zeros[1:]) if all(x == 1 for x in types[i + 1:j])]


for n in (4, 5, 6, 7, 8):
    steps = list(range(1, n - 2))                                # l-1 for l = 2, ..., n-2
    bottom = one_minus([1] * n + steps)
    top = [0] * (3 * len(bottom))

    def add(sign, power, f):
        for i, x in enumerate(f):
            top[power + i] += sign * x

    add(1, 0, one_minus(steps))
    for last in range(3, n + 1):
        for types in product((0, 1, 2), repeat=last - 1):
            if gaps(types):
                add(-1, 1 + sum(types), one_minus([1] * (n - 1 - types.count(2)) + steps))
    for types in product((0, 1, 2), repeat=n - 1):               # types of vertices 2, ..., n: index i is vertex i + 2
        g = gaps(types)
        if g and not any(any(types[j + 1:]) for j in g):
            used = [i + 1 for i, x in enumerate(types) if x == 2]
            add(-1, 1 + sum((i + 1) * x for i, x in enumerate(types)), one_minus([1] * (n - 1) + [k for k in steps if k not in used]))
    while top[-1] == 0:
        top.pop()
    h = (n - 1) * (n - 2) // 2 - 1
    demand(len(top) - len(bottom) == h and Fr(top[-1], bottom[-1]) == 1, 'degree of the rational function', n)
    series = []
    for c in range(h + 40):
        series.append((top[c] if c < len(top) else 0) - sum(bottom[k] * series[c - k] for k in range(1, min(c, len(bottom) - 1) + 1)))
    G = Graph(n, [(1, 0), (0, 2)] + [(k, k + 1) for k in range(2, n - 1)])       # order on the path: 1, 0, 2, 3, ..., n-1
    for c in range({4: 24, 5: 15, 6: 11, 7: 8, 8: 6}[n]):
        demand(G.count(c)[0] == series[c], 'the series is not the series of R(c)', n, c)
    for line in data:
        if line['name'] in ('path, inner vertex', 'path with %d vertices, second vertex' % n) and line['n'] == n:
            demand(line['c0'] == h + 1 and all(series[c] == value(line, c) for c in range(h + 1, h + 40)), 'path', n)
            demand(series[h] == value(line, h) + 1, 'path', n)
print('4. the rational function (4.2) for paths with 4 to 8 vertices has the degree (n-1)(n-2)/2 - 1')

# 5. The persistent system of the introduction: moves of the game and the move that adds a chip at the start
for n, edges in ((2, [(0, 1)]), (2, [(0, 1)] * 3), (3, [(0, 1), (0, 2)]), (3, [(0, 1), (1, 2), (0, 2)]), (4, [(0, 1), (0, 2), (2, 3)])):
    G, most = Graph(n, edges), 11
    seen, todo = {(0,) * n}, [(0,) * n]
    while todo:
        t = todo.pop()
        after = [tuple(t[w] - (G.deg[v] if w == v else -G.near[v][w]) for w in range(n)) for v in range(n) if t[v] >= G.deg[v]]
        if sum(t) < most:
            after.append((t[0] + 1,) + t[1:])
        for u in after:
            if u not in seen:
                seen.add(u)
                todo.append(u)
    demand(all(sum(sum(t) == c for t in seen) == G.count(c)[0] for c in range(most + 1)), 'persistent system', edges)
print('5. the states of the persistent system, counted by the number of chips, are the numbers R(c)')
print('CONFIRMED')
