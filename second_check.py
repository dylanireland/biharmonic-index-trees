#!/usr/bin/env python3
"""Second program for the paper "The biharmonic index of trees: proof of a conjecture of Siami and Motee".

It shares no code with verify.py and follows the proof. All numbers in parts 1 to 5 are whole numbers.

Every tree can be numbered 0, ..., n-1 so that every vertex except 0 has exactly one neighbor with a smaller number.
The program goes through all (n-1)! lists of such neighbors. So it meets every tree, most of them several times.

1. The matrix -PDP/2, where D has the distances and P subtracts the mean, is the pseudoinverse of the Laplacian matrix,
   and the sum of the squares of its entries is S(T)/n^2, where S(T) is found by counting paths (Lemma 4).
2. Theorem 2 in the form (n-1)(n^2-n-1) <= S(T) <= n^2(n^2-1)(2n^2+7)/180, with the cases of equality.
3. The three parts of S(T) and S(T') in the proof of Lemma 5, for every pair of pendant paths at a vertex.
4. The properties of the difference Delta(n), for paths with up to 30 vertices.
5. The formula for S of the path, for up to 300 vertices.
6. The function h in the proof of Proposition 6, in floating point arithmetic: h(1) = h(n) = 0, h is positive between 0 and
   n except at 1, and its derivative changes its sign exactly twice, first at 1.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import sys
from collections import Counter
from itertools import combinations, product
from math import log


def need(ok, text, data=None):
    if not ok:
        print('ERROR in', text, data)
        sys.exit(1)


def sigma(l):
    return sum(i * i for i in range(1, l + 1))


def c(j):
    return j * j + 2 * sigma(j - 1)


C = [c(j) for j in range(400)]
for j in range(400):
    need(3 * C[j] == j * (2 * j * j + 1), 'formula for c_j', j)


def F(n, l):
    return sum((n - j) ** 2 * C[j] for j in range(1, l + 1))


def ways(T, root):
    """For every vertex of the tree T (a dictionary of sets) the set of edges between it and the root."""
    way, front = {root: frozenset()}, [root]
    while front:
        v = front.pop()
        for w in T[v]:
            if w not in way:
                way[w] = way[v] | {frozenset((v, w))}
                front.append(w)
    return way


def path_counts(T):
    """N[e, f] = number of pairs of vertices whose path contains the edges e and f."""
    way, N = ways(T, 0), Counter()
    for u, v in combinations(T, 2):
        N.update(product(way[u] ^ way[v], repeat=2))
    return way, N


def total(N, first, second):
    return sum(N[e, f] ** 2 for e in first for f in second)


def lemma_formula(T, way, S):
    n = len(T)
    D = [[len(way[u] ^ way[v]) for v in range(n)] for u in range(n)]
    row = [sum(r) for r in D]
    X = [[n * n * D[u][v] - n * row[u] - n * row[v] + sum(row) for v in range(n)] for u in range(n)]
    for u in range(n):
        need(sum(X[u]) == 0, 'row sum', T)
        for v in range(n):
            need(sum(X[u][v] - X[w][v] for w in T[u]) == 2 * n - 2 * n * n * (u == v), 'pseudoinverse', T)
    need(sum(x * x for r in X for x in r) == 4 * n * n * S, 'Lemma 4', T)


def lemma_step(T, N, S):
    """All pairs of pendant paths at a vertex u. Returns their number."""
    n, number = len(T), 0
    for u in T:
        if len(T[u]) < 3:
            continue
        way = ways(T, u)
        legs = []
        for w in T[u]:
            leg = sorted((v for v in T if frozenset((u, w)) in way[v]), key=lambda v: len(way[v]))
            if all(len(T[v]) <= 2 for v in leg):
                legs.append(leg)
        for P, Q in combinations(legs, 2):
            number += 1
            a, b = len(P), len(Q)
            new = {v: set(T[v]) for v in T}
            new[u].discard(Q[0])
            new[Q[0]].discard(u)
            new[Q[0]].add(P[-1])
            new[P[-1]].add(Q[0])
            _, M = path_counts(new)
            inside = {e for v in T if v not in P + Q for e in way[v]}
            old_out = way[P[-1]] | way[Q[-1]]
            new_out = ways(new, u)[Q[-1]]
            need(len(inside) == n - 1 - a - b > 0 and len(old_out) == len(new_out) == a + b, 'edges', T)
            need(all(N[e, f] == M[e, f] for e in inside for f in inside), 'both edges in R', T)
            t = sum(sum(f in way[v] for v in T) ** 2 for f in inside)
            need(total(N, old_out, inside) == (sigma(a) + sigma(b)) * t, 'one edge in R, T', T)
            need(total(M, new_out, inside) == sigma(a + b) * t, "one edge in R, T'", T)
            need(total(N, old_out, old_out) == F(n, a) + F(n, b) + 2 * sigma(a) * sigma(b), 'no edge in R, T', T)
            need(total(M, new_out, new_out) == F(n, a + b), "no edge in R, T'", T)
            need(sum(x * x for x in M.values()) > S, 'Lemma 5', T)
    return number


for n in range(3, 9):
    low, high = (n - 1) * (n * n - n - 1), n * n * (n * n - 1) * (2 * n * n + 7) // 180
    lists = steps = 0
    for smaller in product(*(range(i) for i in range(1, n))):
        T = {v: set() for v in range(n)}
        for v, w in enumerate(smaller, 1):
            T[v].add(w)
            T[w].add(v)
        way, N = path_counts(T)
        S = sum(x * x for x in N.values())
        degree = max(len(x) for x in T.values())
        need(low <= S <= high and (S == low) == (degree == n - 1) and (S == high) == (degree == 2), 'Theorem 2', T)
        lemma_formula(T, way, S)
        steps += lemma_step(T, N, S)
        lists += 1
    print('n = %d: %4d numbered trees, S from %d to %d, %5d joining steps' % (n, lists, low, high, steps), flush=True)

for a in range(1, 30):
    for b in range(1, min(a, 30 - a) + 1):
        m = a + b + 1
        delta = [F(n, a + b) - F(n, a) - F(n, b) - 2 * sigma(a) * sigma(b) for n in range(m, m + 42)]
        need(delta[0] == 0 and all(x < y for x, y in zip(delta, delta[1:])), 'Delta', (a, b))
        terms = [(2 * j + 1) * C[m - j] - (2 * (m - j) + 1) * C[j] for j in range(1, b + 1)]
        need(min(terms) > 0 and sum(terms) == delta[1], 'terms of the sum', (a, b))
print('Delta(a+b+1) = 0 and Delta grows, for a+b <= 30 and 41 steps')

for n in range(2, 301):
    need(180 * F(n, n - 1) == n * n * (n * n - 1) * (2 * n * n + 7), 'S of the path', n)
print('S of the path agrees with the formula, n = 2, ..., 300')

for n in list(range(3, 61)) + [100, 1000]:
    for p in (0.1, 0.5, 1, 1.5, 2, 3, 7.5):
        alpha = (n ** -p - 1 + p * log(n)) / (n - 1 - log(n))
        grid = [i / 100 for i in range(1, 300)] + [3 + (n - 3) * i / 2000 for i in range(2001)]
        h = [x ** -p - 1 - alpha * (x - 1) + (p + alpha) * log(x) for x in grid]
        slope = [-p * x ** -p - alpha * x + p + alpha for x in grid]          # x times the derivative of h
        need(abs(h[99]) < 1e-12 and abs(h[-1]) < 1e-9 and grid[99] == 1 and grid[-1] == n, 'zeros of h', (n, p))
        need(all(y > 0 for x, y in zip(grid, h) if x != 1 and x < n), 'h is positive', (n, p))
        signs = [y > 0 for x, y in zip(grid, slope) if x != 1]
        changes = [i for i in range(1, len(signs)) if signs[i] != signs[i - 1]]
        need(len(changes) == 2 and changes[0] == 99 and signs[99], 'signs of the derivative of h', (n, p))
print('the function h has the properties used in the proof of Proposition 6, for 60 values of n and 7 values of p')
print('CONFIRMED')
