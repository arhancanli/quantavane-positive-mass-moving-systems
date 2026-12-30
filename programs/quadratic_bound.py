#!/usr/bin/env python3
"""Numerical test of the lower bound for quadratic Hamiltonians (Section 5 of the paper) with 1 to 6 modes.

A positive real quadratic form h(x, p) is written as  <alpha, D alpha> + Re <alpha, K conj(alpha)>,  alpha = (x + i p)/sqrt 2.
The normal ordered quantum Hamiltonian has the lowest value  e0 = (sum of the symplectic eigenvalues - trace D)/2.
Checks:  e0 >= - (1/2) trace(K* D^-1 K)   and   (K* D^-1 K)^T <= D.
Controls that have to fail for some sample: the first with 0.49 in place of 1/2, the second without the transposition.
Requires numpy. Prints one line that begins with RESULT and ends with exit code 1 if a check fails.
"""
import sys
import numpy as np


def split(h):
    n = h.shape[0] // 2
    a, b, c = h[:n, :n], h[:n, n:], h[n:, n:]
    return (a + c) / 2 - 1j * (b - b.T) / 2, (a - c) / 2 + 1j * (b + b.T) / 2


def lowest(h, d):
    n = h.shape[0] // 2
    j = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    return np.abs(np.linalg.eigvals(j @ h).imag).sum() / 4 - np.trace(d).real / 2


def main():
    rng = np.random.default_rng(1)
    samples = []
    for _ in range(600):
        n = int(rng.integers(1, 7))
        m = rng.normal(size=(2 * n, 2 * n))
        samples.append(m @ m.T * np.exp(rng.normal()) + np.diag(np.exp(2 * rng.normal(size=2 * n))))
    for gap in (1e-2, 1e-4, 1e-6):                       # one mode, D = 1 and K = 1 - gap: the bound is almost attained
        samples.append(np.diag([2 - gap, gap]))
    worst, worst49, order, order_wrong, split_error = 9.0, 9.0, 9.0, 9.0, 0.0
    for h in samples:
        n = h.shape[0] // 2
        d, k = split(h)
        z = rng.normal(size=2 * n)
        al = (z[:n] + 1j * z[n:]) / np.sqrt(2)
        value = (al.conj() @ d @ al).real + (al.conj() @ k @ al.conj()).real
        split_error = max(split_error, abs(value - z @ h @ z / 2) / (1 + abs(value)))
        scale = 1 + np.trace(d).real
        q = k.conj().T @ np.linalg.inv(d) @ k
        e0 = lowest(h, d)
        worst = min(worst, (e0 + 0.5 * np.trace(q).real) / scale)
        worst49 = min(worst49, (e0 + 0.49 * np.trace(q).real) / scale)
        order = min(order, np.linalg.eigvalsh(d - q.T).min() / scale)
        order_wrong = min(order_wrong, np.linalg.eigvalsh(d - q).min() / scale)
    good = True

    def check(name, ok):
        nonlocal good
        good = good and bool(ok)
        print('%s: %s' % (name, 'passed' if ok else 'FAILED'))

    print('%d samples' % len(samples))
    check('decomposition into D and K (largest error %.1e)' % split_error, split_error < 1e-10)
    check('lower bound with 1/2 (smallest margin %.3e)' % worst, worst > -1e-9)
    check('control: 0.49 in place of 1/2 is rejected (smallest margin %.3e)' % worst49, worst49 < -1e-4)
    check('operator inequality (smallest eigenvalue %.3e)' % order, order > -1e-9)
    check('control: without the transposition it is rejected (smallest eigenvalue %.3e)' % order_wrong, order_wrong < -1e-4)
    print('RESULT ALL CHECKS PASSED' if good else 'RESULT NOT PASSED')
    return 0 if good else 1


if __name__ == '__main__':
    sys.exit(main())
