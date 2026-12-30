#!/usr/bin/env python3
"""Exact test of the Einstein tensor used in the example (Section 10 of the paper), in fractions, standard library only.

For ds^2 = - u^-4 dt^2 + u^4 dx^2 at a point with random rational values of u, its gradient and its second derivatives:
   G(n,n) = - 4 u^-5 Lap u,   G_ti = 0,   G_ij = 4 u^-2 (delta_ij |du|^2 - 2 d_i u d_j u).
Controls that have to fail: the lapse u^-1 in place of u^-2, and the factor 1 in place of 2 in G_ij.
Also the margin rho - 2|J| - |S| of the stress tensor with rho = (A+B)/2, J = 0, S = (A/2 - B/6) delta is min(2B/3, A + B/3).
Prints one line that begins with RESULT and ends with exit code 1 if a check fails.
"""
import random
import sys
from fractions import Fraction as Fr

R4 = range(4)


def power(u, du, ddu, p):
    """Value, gradient and second derivatives of u^p; index 0 is time, u does not depend on it."""
    v = u ** p
    d = [p * u ** (p - 1) * du[a] for a in R4]
    dd = [[p * (p - 1) * u ** (p - 2) * du[a] * du[b] + p * u ** (p - 1) * ddu[a][b] for b in R4] for a in R4]
    return v, d, dd


def einstein(diagonal):
    """Einstein tensor of a diagonal metric from values, first and second derivatives of its entries."""
    zero, half = Fr(0), Fr(1, 2)
    g = [[diagonal[a][0] if a == b else zero for b in R4] for a in R4]
    gi = [[1 / diagonal[a][0] if a == b else zero for b in R4] for a in R4]
    dg = [[[diagonal[a][1][c] if a == b else zero for b in R4] for a in R4] for c in R4]
    ddg = [[[[diagonal[a][2][c][d] if a == b else zero for b in R4] for a in R4] for d in R4] for c in R4]
    low = [[[half * (dg[a][e][b] + dg[b][e][a] - dg[e][a][b]) for b in R4] for a in R4] for e in R4]
    gam = [[[gi[c][c] * low[c][a][b] for b in R4] for a in R4] for c in R4]
    dgam = [[[[-gi[c][c] * dg[d][c][c] * gi[c][c] * low[c][a][b]
               + gi[c][c] * half * (ddg[d][a][c][b] + ddg[d][b][c][a] - ddg[d][c][a][b]) for b in R4] for a in R4] for c in R4] for d in R4]
    ric = [[sum(dgam[c][c][a][b] - dgam[b][c][a][c] for c in R4)
            + sum(gam[c][c][e] * gam[e][a][b] - gam[c][b][e] * gam[e][a][c] for c in R4 for e in R4) for b in R4] for a in R4]
    scalar = sum(gi[a][a] * ric[a][a] for a in R4)
    return [[ric[a][b] - half * scalar * g[a][b] for b in R4] for a in R4]


def main():
    rng = random.Random(7)
    good = True

    def check(name, ok):
        nonlocal good
        good = good and bool(ok)
        print('%s: %s' % (name, 'passed' if ok else 'FAILED'))

    def rational():
        return Fr(rng.randint(-9, 9), rng.randint(1, 7))

    ok = control_lapse = control_factor = True
    for _ in range(12):
        u = Fr(rng.randint(3, 20), rng.randint(3, 9))
        du = [Fr(0)] + [rational() for _ in range(3)]
        ddu = [[Fr(0)] * 4 for _ in R4]
        for i in range(1, 4):
            for j in range(i, 4):
                ddu[i][j] = ddu[j][i] = rational()
        lap = sum(ddu[i][i] for i in range(1, 4))
        sq = sum(du[i] ** 2 for i in range(1, 4))

        def tensors(p):
            v, d, dd = power(u, du, ddu, p)
            space = power(u, du, ddu, 4)
            return einstein([(-v, [-e for e in d], [[-e for e in r] for r in dd]), space, space, space])

        def agrees(G, lapse2, factor):
            fine = G[0][0] / lapse2 == -4 * lap / u ** 5 and all(G[0][i] == 0 == G[i][0] for i in range(1, 4))
            return fine and all(G[i][j] == 4 * ((sq if i == j else 0) - factor * du[i] * du[j]) / u ** 2
                                for i in range(1, 4) for j in range(1, 4))

        G = tensors(-4)
        ok = ok and agrees(G, u ** -4, 2)
        control_factor = control_factor and not agrees(G, u ** -4, 1)
        control_lapse = control_lapse and not agrees(tensors(-2), u ** -2, 2)
    check('Einstein tensor for the lapse u^-2, 12 random points, exact', ok)
    check('control: factor 1 in place of 2 is rejected', control_factor)
    check('control: lapse u^-1 is rejected', control_lapse)
    fine = True
    for _ in range(200):
        a, b = Fr(rng.randint(1, 50), rng.randint(1, 50)), Fr(rng.randint(1, 50), rng.randint(1, 50))
        margin = (a + b) / 2 - abs(a / 2 - b / 6)
        fine = fine and margin == min(2 * b / 3, a + b / 3) and margin > 0
    check('margin of the stress tensor of the squeezed quanta, 200 random pairs, exact', fine)
    print('RESULT ALL CHECKS PASSED' if good else 'RESULT NOT PASSED')
    return 0 if good else 1


if __name__ == '__main__':
    sys.exit(main())
