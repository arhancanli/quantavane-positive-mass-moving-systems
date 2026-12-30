#!/usr/bin/env python3
"""Numerical test of the identity of Section 4 of the paper, for a classical massive scalar field in 1+1 dimensions.

  P = E_in + (five terms),   P = int F dt int T_ab n^a Y^b dv,   Y = f0 n,   y = Y - d/dtau,
  term 1: (A - 1) T_ab nabla^a X^b                      term 2: - w_inf^b T_ab nabla^a Phi
  term 3: g^{a1} (d_x w - Phi d_x w_inf)^b T_ab          term 4: Gamma^{ab}_c (w - Phi w_inf)^c T_ab
  term 5: - g^{a1} y^b (d_x A) T_ab

The metric depends on time and space, is flat in the past, and the time function t(tau, x) of the slices is not tau. The identity uses
only that T_ab is conserved, so a mass is allowed. The field equation is solved with Fourier derivatives and a Runge-Kutta method of
order 4, all derivatives of the metric and of the windows come from the analytic functions. The residual must tend to zero on three
grids. Controls: with one of the five terms taken with the wrong sign the residual must stay far above the residual of the identity.
The weight f^ab of the paper is set to zero, since it stands on both sides.
Requires numpy. Prints one line that begins with RESULT and ends with exit code 1 if a check fails.
"""
import sys
import numpy as np

TH = 0.4      # switching time theta (ell = sqrt(1 + x^2), L = 1)
W = 0.3       # width of the window F
M2 = 0.7      # square of the mass
H = 1e-3      # step of the seven point formula for derivatives of the analytic functions
C7 = np.array([-1, 9, -45, 0, 45, -9, 1]) / 60.0


def step(z):
    z = np.asarray(z, float)
    a = np.where(z > 0, np.exp(-1 / np.maximum(z, 1e-3)), 0.0)
    b = np.where(z < 1, np.exp(-1 / np.maximum(1 - z, 1e-3)), 0.0)
    return a / (a + b)


def ell(x):
    return np.sqrt(1 + x * x)


def metric(t, x):
    """N, beta, gamma of the metric that is flat for |t| > 2 TH ell."""
    z = step(2 - np.abs(t) / (TH * ell(x)))
    g = np.exp(-x * x / 4)
    return (1 + z * (-0.3 * np.cos(0.8 * t) * g - 0.1 / ell(x)), z * 0.35 * np.sin(x + 0.5 * t) * g,
            1 + z * (0.8 * np.cos(0.6 * t + 0.5 * x) * g + 0.2 / ell(x)))


def time_function(t, x):
    return t * (1 + 0.15 * np.exp(-x * x / 3) * np.cos(t) + 0.05 / ell(x))


def A(t, x):
    return np.where(np.abs(t) <= 0.6, step(time_function(np.clip(t, -0.6, 0.6), x) / W + 0.5), (t > 0) * 1.0)


def Phi(t, x):
    return step(t / (TH * ell(x)) + 0.5)


def f0(t, x):
    return 1 + 0.4 * np.cos(1.3 * t + x) * np.exp(-x * x / 5)


def Dt(f, t, x):
    return sum(c * np.array(f(t + (j - 3) * H, x)) for j, c in enumerate(C7) if c) / H


def Dx(f, t, x):
    return sum(c * np.array(f(t, x + (j - 3) * H)) for j, c in enumerate(C7) if c) / H


def g_low(t, x):
    N, b, g = metric(t, x)
    return np.array([[-N * N + g * b * b, g * b], [g * b, g]])


def g_up(t, x):
    N, b, g = metric(t, x)
    return np.array([[-1 / N**2, b / N**2], [b / N**2, 1 / g - b * b / N**2]])


smallest = [9.0]     # minimum of -g(dt, dt) in the window


def y_field(t, x):
    dt = np.array([Dt(time_function, t, x), Dx(time_function, t, x)])
    u = np.einsum('ac...,c...->a...', g_up(t, x), dt)
    q = -(dt * u).sum(0)
    if abs(t) <= 0.2:
        smallest[0] = min(smallest[0], q.min())
    q = np.where(q > 0, q, 1.0)
    r = -f0(t, x) * u / np.sqrt(q)
    r[0] = r[0] - 1
    return r


def dw(t, x):
    return y_field(t, x) * Dt(A, t, x)


GN, GW = np.polynomial.legendre.leggauss(4)


def run(nx, dt):
    length = 30.0
    x = -length / 2 + length / nx * np.arange(nx)
    dx = length / nx
    t0, t1 = -5.0, 2.0
    nt = int(round((t1 - t0) / dt))
    k = 2j * np.pi * np.fft.fftfreq(nx, dx)
    k[nx // 2] = 0

    def ddx(f):
        return np.fft.ifft(k * np.fft.fft(f)).real

    if not (2 * TH * ell(x[np.abs(x) < 5.9])).max() < abs(t0):
        raise ValueError('the metric is not flat at the initial time on the support of the field')

    def rhs(t, p, q):
        N, b, g = metric(t, x)
        s = np.sqrt(g)
        px = ddx(p)
        return N * q / s + b * px, ddx(N / s * px + b * q) - N * s * M2 * p

    def increment(f, t):
        if abs(t) >= 0.4:
            return 0.0
        return sum(w * np.array(f(t + dt * (1 + z) / 2, x)) for z, w in zip(GN, GW)) * dt / 2

    w_inf = np.zeros((2, nx))
    dw_inf = np.zeros((2, nx))
    for i in range(nt):
        t = t0 + i * dt
        w_inf = w_inf + increment(dw, t)
        dw_inf = dw_inf + increment(lambda s, z: Dx(dw, s, z), t)
    p = np.exp(-(x - 0.5)**2 * 1.5) * np.cos(3 * x)
    q = 2 * np.exp(-(x + 0.4)**2 * 1.5) * np.sin(2 * x)
    e_in = 0.5 * (q * q + ddx(p)**2 + M2 * p * p).sum() * dx
    w = np.zeros((2, nx))
    wx = np.zeros((2, nx))
    total = np.zeros(6)
    for i in range(nt + 1):
        t = t0 + i * dt
        N, b, g = metric(t, x)
        s = np.sqrt(g)
        fx = ddx(p)
        d = np.array([N * q / s + b * fx, fx])
        U, G = g_up(t, x), g_low(t, x)
        T = np.einsum('a...,c...->ac...', d, d) - 0.5 * G * (np.einsum('ac...,a...,c...->...', U, d, d) + M2 * p * p)
        dg = np.array([Dt(g_low, t, x), Dx(g_low, t, x)])
        low = 0.5 * (np.einsum('afc...->fac...', dg) + np.einsum('cfa...->fac...', dg) - dg)
        Gam = np.einsum('ef...,fac...->eac...', U, low)
        dA = np.array([Dt(A, t, x), Dx(A, t, x)])
        dP = np.array([Dt(Phi, t, x), Dx(Phi, t, x)])
        uA = np.einsum('ac...,c...->a...', U, dA)
        uP = np.einsum('ac...,c...->a...', U, dP)
        a_, ph = A(t, x), Phi(t, x)
        yy = y_field(t, x) if abs(t) < 0.4 else np.zeros((2, nx))
        Y = yy.copy()
        Y[0] += 1
        weight = N * s * dx * dt * (0.5 if i in (0, nt) else 1.0)
        nX = np.einsum('ae...,ce...->ac...', U, Gam[:, :, 0])
        parts = (-np.einsum('a...,c...->ac...', uA, Y), (a_ - 1) * nX, -np.einsum('a...,c...->ac...', uP, w_inf),
                 np.einsum('a...,c...->ac...', U[:, 1], wx - ph * dw_inf),
                 np.einsum('ae...,cef...,f...->ac...', U, Gam, w - ph * w_inf),
                 -np.einsum('a...,c...->ac...', U[:, 1] * dA[1], yy))
        total += np.array([(T * Z * weight).sum() for Z in parts])
        if i < nt:
            w = w + increment(dw, t)
            wx = wx + increment(lambda r, z: Dx(dw, r, z), t)
            a1, b1 = rhs(t, p, q)
            a2, b2 = rhs(t + dt / 2, p + dt / 2 * a1, q + dt / 2 * b1)
            a3, b3 = rhs(t + dt / 2, p + dt / 2 * a2, q + dt / 2 * b2)
            a4, b4 = rhs(t + dt, p + dt * a3, q + dt * b3)
            p = p + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            q = q + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
    P, terms = total[0], total[1:]
    residual = P - e_in - terms.sum()
    print('grid %4d, dt %.4f: P = %.8f, E_in = %.8f, terms %s' % (nx, dt, P, e_in, ' '.join('%+.4e' % v for v in terms)))
    print('    residual %+.2e' % residual)
    print('    controls, one term with the wrong sign: %s' % ' '.join('%+.2e' % v for v in residual + 2 * terms), flush=True)
    return abs(residual), np.abs(residual + 2 * terms)


def main():
    good = True

    def check(name, ok):
        nonlocal good
        good = good and bool(ok)
        print('%s: %s' % (name, 'passed' if ok else 'FAILED'))

    runs = [run(300, 0.02), run(600, 0.01), run(1000, 0.005)]
    check('the time function is timelike in the window (smallest value %.3f)' % smallest[0], 0 < smallest[0] < 9)
    check('the residual falls by a factor of at least 10 from grid to grid', runs[1][0] < runs[0][0] / 10 and runs[2][0] < runs[1][0] / 10)
    check('the residual on the finest grid is below 1e-7', runs[2][0] < 1e-7)
    for j in range(5):
        check('control %d is rejected (at least 100 times the residual)' % (j + 1), runs[2][1][j] > 100 * runs[2][0] and runs[2][1][j] > 1e-6)
    print('RESULT ALL CHECKS PASSED' if good else 'RESULT NOT PASSED')
    return 0 if good else 1


if __name__ == '__main__':
    sys.exit(main())
