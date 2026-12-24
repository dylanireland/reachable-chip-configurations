# Checks statements of "The number of reachable chip configurations is eventually a quasipolynomial" from the
# rules of the game. Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an
# error.
#
# The game: a graph with vertices 0, ..., n-1, chips on its vertices. A vertex with at least as many chips as its
# degree may fire: it sends one chip along each of its edges. R(c) is the number of configurations that can be
# reached from c chips on vertex 0, the start included.
#
# The file quasipolynomials.json has one line for every graph:
#   n, edges        the graph, the start is always vertex 0
#   trees           the number of spanning trees
#   exponent        the exponent of the critical group
#   c0, period      R(c) = q(c) for c0 <= c <= computed_to, but not for c = c0 - 1; q has this period
#   scale, q        scale * q(c) = sum over k of q[k][c mod len(q[k])] * c**k
import json
import os
import sys
import time
from fractions import Fraction
from itertools import permutations, product
from math import factorial

BITS = 7                       # a configuration is one number with 7 bits for every vertex
MASK = (1 << BITS) - 1
began = time.time()


def check(condition, *what):
    if not condition:
        print('ERROR:', *what)
        sys.exit(1)


def say(*words):
    print('%5.1f s ' % (time.time() - began), *words)
    sys.stdout.flush()


def matrix(n, edges):
    a = [[0] * n for _ in range(n)]
    for v, w in edges:
        a[v][w] += 1
        a[w][v] += 1
    return a


def reachable(a, start):
    # all configurations that can be reached, by the rules of the game; a[v][w] = number of edges from v to w
    n = len(a)
    moves = []
    for v in range(n):
        d = sum(a[v])
        moves.append((BITS * v, d, sum(a[v][w] << (BITS * w) for w in range(n)) - (d << (BITS * v))))
    first = sum(x << (BITS * v) for v, x in enumerate(start))
    seen, new = {first}, {first}
    while new:
        found = set()
        for shift, d, change in moves:
            found.update([t + change for t in new if (t >> shift) & MASK >= d])
        new = found - seen
        seen |= new
    return seen


def unpack(t, n):
    return tuple((t >> (BITS * v)) & MASK for v in range(n))


def R(a, c):
    return len(reachable(a, [c] + [0] * (len(a) - 1)))


def q(g, c):
    return Fraction(sum(row[c % len(row)] * c ** k for k, row in enumerate(g['q'])), g['scale'])


def determinant(m):
    m, r = [[Fraction(x) for x in row] for row in m], Fraction(1)
    for i in range(len(m)):
        k = next((k for k in range(i, len(m)) if m[k][i]), None)
        if k is None:
            return Fraction(0)
        if k != i:
            m[i], m[k], r = m[k], m[i], -r
        r *= m[i][i]
        for k in range(i + 1, len(m)):
            f = m[k][i] / m[i][i]
            m[k] = [x - f * y for x, y in zip(m[k], m[i])]
    return r


def spanning_trees(a):
    n = len(a)
    return determinant([[(sum(a[v]) if v == w else 0) - a[v][w] for w in range(1, n)] for v in range(1, n)])


def rooted_graphs(n):
    # all connected simple graphs with a marked vertex 0, one from every isomorphism class, as lists of edges
    pairs = [(v, w) for v in range(n) for w in range(v + 1, n)]
    renamings = [(0,) + p for p in permutations(range(1, n))]
    done, result = set(), []
    for choice in product((0, 1), repeat=len(pairs)):
        edges = [e for e, x in zip(pairs, choice) if x]
        if frozenset(edges) in done:
            continue
        done.update(frozenset(tuple(sorted((p[v], p[w]))) for v, w in edges) for p in renamings)
        part = {0}
        for _ in range(n):
            part |= {w for e in edges for w in e if part & set(e)}
        if len(part) == n:
            result.append(edges)
    return result, renamings


def shape(edges, v=0, parent=None):
    # a tree with a marked vertex, up to isomorphism
    near = [w for e in edges for w in e if v in e and w not in (v, parent)]
    return tuple(sorted(shape(edges, w, v) for w in near))


def polynomial(g):
    # the last column of the table in the paper
    text = ''
    for k in range(g['n'] - 1, -1, -1):
        row = g['q'][k]
        if row == [0]:
            continue
        power = '' if k == 0 else 'c' if k == 1 else 'c^%d' % k
        if len(row) > 1:
            minus = all(x <= 0 for x in row)
            text += (' - [' if minus else ' + [') + ','.join(str(-x if minus else x) for x in row) + ']' + power
        else:
            size = '' if abs(row[0]) == 1 and k else str(abs(row[0]))
            text += (' - ' if row[0] < 0 else ' + ' if text else '') + size + power
    return text.strip()


data = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'quasipolynomials.json')))

# 1. The file has every connected simple graph with at most 5 vertices and every tree with 6 or 7 vertices, with every choice
#    of the start, once.
for n in range(1, 6):
    graphs, renamings = rooted_graphs(n)
    known = {}
    for g in data:
        if g['n'] == n:
            for p in renamings:
                known[frozenset(tuple(sorted((p[v], p[w]))) for v, w in g['edges'])] = g
    check(all(frozenset(e) in known for e in graphs), 'a graph is missing in the file')
    check(len(graphs) == sum(g['n'] == n for g in data), 'number of graphs')
for n, number in ((6, 20), (7, 48)):
    shapes = set()
    for parents in product(*[range(v) for v in range(1, n)]):
        shapes.add(shape([(p, v + 1) for v, p in enumerate(parents)]))
    listed = [shape(g['edges']) for g in data if g['n'] == n]
    check(len(shapes) == len(listed) == number and shapes == set(listed), 'trees')
small = [g for g in data if g['n'] <= 5]
say('the file has all %d connected simple graphs with a start and at most 5 vertices, and %d trees with 6 or 7'
    % (len(small), len(data) - len(small)))

# 2. The coefficients: degree n-1, the two leading coefficients of the paper, the period.
for g in data:
    n, trees = g['n'], spanning_trees(matrix(g['n'], g['edges']))
    check(trees == g['trees'], 'spanning trees', g)
    check(len(g['q']) == n and g['q'][n - 1] == [Fraction(g['scale'], factorial(n - 1) * trees)], 'leading coefficient', g)
    if n >= 3:
        check(g['q'][n - 2] == [Fraction(n * g['scale'], 2 * factorial(n - 2) * trees)], 'second coefficient', g)
    for step in range(1, g['period'] + 1):
        same = all(row[i] == row[(i + step) % len(row)] for row in g['q'] for i in range(len(row)))
        check(same == (step == g['period']), 'period', g)
    check(all(q(g, c).denominator == 1 for c in range(g['period'])), 'values are integers', g)
    check(g['period'] % g['exponent'] == 0, 'the period is not a multiple of the exponent', g)
check(sum(g['c0'] > 2 * len(g['edges']) - g['n'] for g in small) == 22 and len(small) == 74, 'number of cases with c0 > 2E-n')
for name, n, period in (('path, inner vertex', 4, 1), ('path with 5 vertices, second vertex', 5, 2), ('path with 6 vertices, second vertex', 6, 6),
                        ('path with 7 vertices, second vertex', 7, 12), ('cycle with 5 vertices', 5, 10)):
    g = next(g for g in data if g['name'] == name)
    check(g['n'] == n and g['period'] == period, 'period of', name)
    check(period == 10 or g['c0'] == (n - 1) * (n - 2) // 2, 'threshold of', name)
say('degrees, both leading coefficients and periods are right for all %d graphs in the file' % len(data))

# 3. The numbers R(c), counted by carrying out all moves.
limit = {1: 60, 2: 60, 3: 60, 4: 40, 5: 22, 6: 14, 7: 12}
longer = {'cycle with 5 vertices': 40, 'path with 5 vertices, second vertex': 30, 'path with 6 vertices, second vertex': 20,
          'complete graph with 5 vertices': 60}
total = 0
for g in data:
    a, top = matrix(g['n'], g['edges']), longer.get(g['name'], max(limit[g['n']], g['c0'] + 1))
    values = [R(a, c) for c in range(top + 1)]
    total += sum(values)
    check(all(values[c] == q(g, c) for c in range(g['c0'], top + 1)), 'R(c) is not q(c)', g)
    check(g['c0'] == 0 or values[g['c0'] - 1] != q(g, g['c0'] - 1), 'c0 is too large', g)
    if g['name'] == 'triangle':
        check(values[:10] == [1, 1, 2, 2, 5, 7, 8, 12, 15, 17], 'numbers in the introduction')
say('R(c) = q(c) from c0 on, but not for c0 - 1, for all graphs in the file (%d configurations)' % total)

# 4. The table of the paper.
print()
print('%-30s %5s %5s %3s %3s   %s' % ('graph and start', 'trees', '2E-n', 'c0', 'p', '(n-1)! * trees * q(c)'))
for g in data:
    if g['n'] in (3, 4):
        check(g['scale'] == factorial(g['n'] - 1) * g['trees'], 'scale')
        print('%-30s %5d %5d %3d %3d   %s' % (g['name'], g['trees'], 2 * len(g['edges']) - g['n'], g['c0'], g['period'], polynomial(g)))
print()

# 5. The claim in the proof of Proposition 4.1: which configurations are unreachable on a path from the second vertex.
for n, most in ((4, 24), (5, 15), (6, 11), (7, 9)):
    a = matrix(n, [(v, v + 1) for v in range(n - 1)])
    for c in range(most + 1):
        found = {unpack(t, n) for t in reachable(a, [0, c] + [0] * (n - 2))}
        for t in product(range(c + 1), repeat=n - 1):
            if sum(t) <= c:
                t += (c - sum(t),)
                B = sum((k - 1) * t[k] for k in range(2, n))
                claim = any(t[i] == t[j] == 0 and all(x == 1 for x in t[i + 1:j]) and (t[0] > B or any(t[j + 1:]))
                            for i in range(n) for j in range(i + 1, n))
                check(claim == (t not in found), 'path', t)
say('Proposition 4.1: the claim in the proof is right for paths with 4 to 7 vertices and few chips')

# 6. The certificate (Lemma 2.1), for directed graphs too: a[v][w] is the number of arcs from v to w.
pairs_tested = 0
for n, most, chips, box in ((2, 3, 6, 5), (3, 1, 3, 3), (3, 2, 2, 2)):
    arcs = [(v, w) for v in range(n) for w in range(n) if v != w]
    for number, choice in enumerate(product(range(most + 1), repeat=len(arcs))):
        if most == 2 and number % 7:
            continue
        a = [[0] * n for _ in range(n)]
        for (v, w), x in zip(arcs, choice):
            a[v][w] = x
        d = [sum(row) for row in a]
        vectors = list(product(range(box + 1), repeat=n))
        after = {y: [sum(a[w][v] * y[w] for w in range(n)) - d[v] * y[v] for v in range(n)] for y in vectors}
        for s in product(range(chips + 1), repeat=n):
            can = {y: [s[v] + after[y][v] >= d[v] for v in range(n)] for y in vectors}
            legal = set()
            for x in vectors:          # x comes after all smaller vectors; the last move of a sequence is the firing of some v
                before = [(v, x[:v] + (x[v] - 1,) + x[v + 1:]) for v in range(n) if x[v]]
                if not before or any(y in legal and can[y][v] for v, y in before):
                    legal.add(x)
            for x in vectors:
                condition = all(any(y[v] < x[v] and can[y][v] for v in range(n))
                                for y in product(*[range(k + 1) for k in x]) if y != x)
                check(condition == (x in legal), 'Lemma 2.1', a, s, x)
                pairs_tested += 1
say('Lemma 2.1 is right for %d pairs (s, x), directed graphs included' % pairs_tested)
print('CONFIRMED')
