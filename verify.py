#!/usr/bin/env python3
"""Checks for the paper "The biharmonic index of trees: proof of a conjecture of Siami and Motee".

BH(G) is n times the sum of 1/x^2 over the nonzero eigenvalues x of the Laplacian matrix L of a connected graph G with
n vertices. This program computes it from this definition with whole numbers and fractions, without rounding: it takes
the characteristic polynomial of L and gets the sum from the coefficients.

1. Theorem 2 for all trees with 3 to 12 vertices.
2. Lemma 5 for the same trees: every way to join two pendant paths at a vertex makes BH larger.
3. Section 6 for the same trees: the sum of 1/x^p is smallest only for the star (Proposition 6) and largest only for
   the path, for p = 1, ..., 8.
4. The question at the end of Section 6 for the same trees, in floating point arithmetic: the sum of the k largest
   numbers 1/x is largest for the path, for every k.
5. Corollary 3 for all connected graphs with 3 to 6 vertices.
6. The values for the star and the path agree with formulas (26) and (24) of Siami and Motee.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction
from itertools import accumulate, combinations
from math import comb, sqrt

TREES = {3: 1, 4: 2, 5: 3, 6: 6, 7: 11, 8: 23, 9: 47, 10: 106, 11: 235, 12: 551}   # known numbers of trees
GRAPHS = {3: 4, 4: 38, 5: 728, 6: 26704}               # known numbers of connected graphs with numbered vertices


def check(condition, *what):
    if not condition:
        raise SystemExit('ERROR: ' + ' '.join(map(str, what)))


def lower(n):
    return n * (n - 2) + Fraction(1, n)


def upper(n):
    return Fraction(n * (n * n - 1) * (2 * n * n + 7), 180)


# A graph is a list adj: adj[v] is the list of the neighbors of v.

def polynomial(adj):
    """The coefficients of det(xI - L)/x from the constant term upwards, by the method of Faddeev and LeVerrier."""
    n = len(adj)
    M = [[int(i == j) for j in range(n)] for i in range(n)]
    c = [1]
    for k in range(1, n + 1):
        LM = [[len(adj[i]) * M[i][j] - sum(M[v][j] for v in adj[i]) for j in range(n)] for i in range(n)]
        trace = sum(LM[i][i] for i in range(n))
        check(trace % k == 0, 'characteristic polynomial', adj)
        c.append(-trace // k)
        M = [[LM[i][j] + (c[k] if i == j else 0) for j in range(n)] for i in range(n)]
    check(c[n] == 0 and not any(map(any, M)), 'characteristic polynomial', adj)
    return c[n - 1::-1]


def inverse_power_sums(adj, p_max=2):
    """The sums of 1/x^p over the nonzero eigenvalues x of L for p = 1, ..., p_max, by Newton's identities."""
    q = polynomial(adj)
    check(q[0] != 0, 'graph is not connected', adj)
    e = [Fraction((-1) ** j * q[j], q[0]) for j in range(len(q))] + [0] * p_max
    s = [0]
    for p in range(1, p_max + 1):
        s.append(sum((-1) ** (i - 1) * e[i] * s[p - i] for i in range(1, p)) + (-1) ** (p - 1) * p * e[p])
    return s[1:]


def BH(adj):
    return len(adj) * inverse_power_sums(adj)[1]


def eigenvalues(adj):
    """The eigenvalues of L in increasing order, in floating point arithmetic, by the method of Jacobi."""
    n = len(adj)
    A = [[float(len(adj[i])) if i == j else -float(j in adj[i]) for j in range(n)] for i in range(n)]
    while sum(A[i][j] ** 2 for i in range(n) for j in range(i)) > 1e-22:
        for p in range(n):
            for q in range(p + 1, n):
                if A[p][q]:
                    t = (A[q][q] - A[p][p]) / (2 * A[p][q])
                    t = (1 if t >= 0 else -1) / (abs(t) + sqrt(t * t + 1))
                    c = 1 / sqrt(t * t + 1)
                    s = t * c
                    for row in A:
                        row[p], row[q] = c * row[p] - s * row[q], s * row[p] + c * row[q]
                    A[p], A[q] = [c * x - s * y for x, y in zip(A[p], A[q])], [s * x + c * y for x, y in zip(A[p], A[q])]
    return sorted(A[i][i] for i in range(n))


def largest_sums(adj, square_sum):
    """The sums of the k largest numbers 1/x for k = 1, ..., n-1. The sum of 1/x^2 is compared with the exact one."""
    inverse = [1 / x for x in eigenvalues(adj)[1:]]
    check(abs(sum(y * y for y in inverse) / float(square_sum) - 1) < 1e-9, 'eigenvalues', adj)
    return list(accumulate(inverse))


def rooted(adj, v, parent):
    return tuple(sorted(rooted(adj, w, v) for w in adj[v] if w != parent))


def code(adj):
    """The same for two trees exactly if they differ only by the names of the vertices."""
    return min(rooted(adj, v, None) for v in range(len(adj)))


def trees(n_max):
    """All trees with n = 2, ..., n_max vertices, one of each kind: add a leaf at every vertex of every smaller tree."""
    level = {code([[]]): [[]]}
    for n in range(2, n_max + 1):
        larger = {}
        for adj in level.values():
            for v in range(n - 1):
                new = [list(a) for a in adj] + [[v]]
                new[v].append(n - 1)
                larger.setdefault(code(new), new)
        level = larger
        yield n, list(level.values())


def end_of_path(adj, u, w):
    """The last vertex of the pendant path u, w, ..., or None if the branch at w is not a path."""
    while len(adj[w]) == 2:
        u, w = w, sum(adj[w]) - u
    return w if len(adj[w]) == 1 else None


def joined(adj):
    """All trees that arise if two pendant paths at a vertex of degree at least 3 are joined to one."""
    for u in range(len(adj)):
        if len(adj[u]) >= 3:
            paths = [w for w in adj[u] if end_of_path(adj, u, w) is not None]
            for w in paths:
                for q in paths:
                    if w != q:
                        p = end_of_path(adj, u, w)
                        new = [list(a) for a in adj]
                        new[u].remove(q)
                        new[q].remove(u)
                        new[p].append(q)
                        new[q].append(p)
                        yield new


def connected_graphs(n):
    """All connected graphs on 0, ..., n-1."""
    pairs = list(combinations(range(n), 2))
    for k in range(n - 1, len(pairs) + 1):
        for edges in combinations(pairs, k):
            adj = [[] for _ in range(n)]
            for i, j in edges:
                adj[i].append(j)
                adj[j].append(i)
            seen = [0]
            for v in seen:
                seen.extend(w for w in adj[v] if w not in seen)
            if len(seen) == n:
                yield adj


def leaves(adj):
    return sum(len(a) == 1 for a in adj)


def main():
    for n, all_trees in trees(max(TREES)):
        if n < 3:
            continue
        check(len(all_trees) == TREES[n], 'number of trees', n, len(all_trees))
        steps = 0
        found = []
        for adj in all_trees:
            star, path = max(map(len, adj)) == n - 1, max(map(len, adj)) == 2
            powers = inverse_power_sums(adj, 8)
            found.append((powers, largest_sums(adj, powers[1]), star, path))
            value = n * powers[1]
            check(lower(n) <= value <= upper(n), 'Theorem 2', adj, value)
            check((value == lower(n)) == star and (value == upper(n)) == path, 'equality in Theorem 2', adj, value)
            count = 0
            for new in joined(adj):
                count += 1
                check(leaves(new) == leaves(adj) - 1 and BH(new) > value, 'Lemma 5', adj, new)
            check(path or count > 0, 'no two pendant paths', adj)
            steps += count
        for p in range(1, 9):
            values = [f[0][p - 1] for f in found]
            largest = max(values)
            for v, (_, _, star, path) in zip(values, found):
                check(v >= n - 2 + Fraction(1, n ** p) and (v == n - 2 + Fraction(1, n ** p)) == star, 'Proposition 6', p, n)
                check((v == largest) == path, 'power', p, 'n', n)
        best = next(f[1] for f in found if f[3])
        for _, sums, _, path in found:
            check(path or all(s < b - 1e-6 for s, b in zip(sums, best)), 'sums of the k largest numbers', n)
        print('n = %2d: %3d trees, BH from %s (star) to %s (path), %4d joining steps, all larger'
              % (n, len(all_trees), lower(n), upper(n), steps))
    print('sum of 1/x^p, p = 1, ..., 8, for the same trees: smallest only for the star, largest only for the path')
    print('sum of the k largest numbers 1/x for the same trees: largest for the path, for every k')

    for n in sorted(GRAPHS):
        number = tested = 0
        for adj in connected_graphs(n):
            number += 1
            degrees = [len(a) for a in adj]
            if degrees == sorted(degrees, reverse=True):          # every graph can be numbered in this way
                tested += 1
                path = sum(degrees) == 2 * (n - 1) and max(degrees) == 2
                value = BH(adj)
                check(value == upper(n) if path else value < upper(n), 'Corollary 3', adj, value)
        check(number == GRAPHS[n], 'number of connected graphs', n, number)
        print('n = %2d: Corollary 3 holds for all connected graphs (%d numberings tested)' % (n, tested))

    for n in range(3, 201):
        path = Fraction((n * n - 1) ** 2, 72) - Fraction(comb(n + 2, 5), n)
        star = Fraction(n, 2) + Fraction(1, 2 * n * n) - 1
        check(upper(n) == 2 * n * path and lower(n) == 2 * n * star, 'formulas (24) and (26)', n)
    print('the values for star and path agree with (26) and (24) of Siami and Motee, n = 3, ..., 200')
    print('CONFIRMED')


main()
