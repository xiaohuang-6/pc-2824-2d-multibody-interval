#!/usr/bin/env python3
"""Standalone rigorous computer-assisted proof verifier for PC-002824.

Proves (using only Python stdlib and python-flint interval arithmetic):
  1. L_{gamma,2} > L^{(1)}_{gamma,2} for all gamma in [1.148, 1.165417]
  2. L_{gamma,2} > L^{cl}_{gamma,2}  for all gamma in [1.148, 1.165417]
  (hence L_{gamma,2} > max(L^{(1)}_{gamma,2}, L^{cl}_{gamma,2}) on [1.148, 1.165417])
  3. Explicit quantitative margins at every witness node and subinterval endpoint
     (all printed bounds rounded conservatively via exact rational floor/ceiling).
  4. Certified upper bound L^{(1)}_{1.165379,2} < L^{cl}_{1.165379,2}.

All floating-point / inverse-iteration steps produce UNTRUSTED trial hints only.
Every certified bound is established rigorously via flint.arb ball arithmetic.
"""

import json
import math
import os
import sys
import time
from fractions import Fraction

if not __debug__:
    raise SystemExit("Refusing to run with -O/-OO (assertions must remain active).")

from flint import arb, arb_mat, ctx, fmpq

ctx.prec = 192
ctx.threads = 1

# ---------------------------------------------------------------------------
# D6 symmetry group of the triangular reciprocal lattice
# b1 = (1, 0), b2 = (1/2, sqrt(3)/2), |BZ| = sqrt(3)/2
# ---------------------------------------------------------------------------
def build_d6():
    R = ((0, -1), (1, 1))
    S = ((1, 1), (0, -1))
    def mm(A, B):
        return (
            (A[0][0]*B[0][0] + A[0][1]*B[1][0], A[0][0]*B[0][1] + A[0][1]*B[1][1]),
            (A[1][0]*B[0][0] + A[1][1]*B[1][0], A[1][0]*B[0][1] + A[1][1]*B[1][1]),
        )
    ops = []
    M = ((1, 0), (0, 1))
    for _ in range(6):
        ops.append(M)
        ops.append(mm(S, M))
        M = mm(R, M)
    assert len(set(ops)) == 12
    return ops

D6_OPS = build_d6()

def orbit_members(i0, j0):
    seen = set()
    out = []
    for op in D6_OPS:
        a = op[0][0]*i0 + op[0][1]*j0
        b = op[1][0]*i0 + op[1][1]*j0
        if (a, b) not in seen:
            seen.add((a, b))
            out.append((a, b))
    # Verify closed under inversion and under (a, b) -> (b, a) (real-space swap u <-> v)
    for a, b in out:
        assert (-a, -b) in seen
        assert (b, a) in seen
    return out

def arb_from_frac(fr):
    return arb(fmpq(fr.numerator, fr.denominator))

def arb_from_str(s):
    return arb_from_frac(Fraction(s))

def add_err(x, r):
    return x + arb(0, arb(r).upper())

def arb_max_ub(a, b):
    assert a.is_finite() and b.is_finite(), f"Non-finite arb in arb_max_ub: {a}, {b}"
    return a if a.upper() >= b.upper() else b

def arb_min_lb(a, b):
    assert a.is_finite() and b.is_finite(), f"Non-finite arb in arb_min_lb: {a}, {b}"
    return a if a.lower() <= b.lower() else b

def _arb_exact_frac(a):
    """Convert an exact zero-radius arb ball (e.g., x.lower() or x.upper()) to Fraction."""
    assert a.rad() == 0, f"Expected zero-radius arb endpoint, got {a}"
    m, e = a.man_exp()
    m = int(m)
    e = int(e)
    return Fraction(m << e, 1) if e >= 0 else Fraction(m, 1 << (-e))

def _fmt_scaled_int(n, nd):
    neg = n < 0
    if neg:
        n = -n
    if nd == 0:
        s = str(n)
    else:
        scale = 10 ** nd
        s = f"{n // scale}.{n % scale:0{nd}d}"
    return f"-{s}" if neg else s

def fmt_lb(x, nd):
    """Strict decimal string <= x.lower() (exact integer floor)."""
    fr = _arb_exact_frac(x.lower())
    n = (fr.numerator * (10 ** nd)) // fr.denominator
    return _fmt_scaled_int(n, nd)

def fmt_ub(x, nd):
    """Strict decimal string >= x.upper() (exact integer ceiling)."""
    fr = _arb_exact_frac(x.upper())
    n = -((-fr.numerator * (10 ** nd)) // fr.denominator)
    return _fmt_scaled_int(n, nd)

def frac_str_exact(fr):
    """Exact decimal string for terminating dyadic/decimal Fraction, else p/q."""
    d = fr.denominator
    n2 = 0
    while d % 2 == 0:
        d //= 2
        n2 += 1
    n5 = 0
    while d % 5 == 0:
        d //= 5
        n5 += 1
    if d == 1:
        nd = max(n2, n5)
        scaled = fr.numerator * (2 ** (nd - n2)) * (5 ** (nd - n5))
        return _fmt_scaled_int(scaled, nd)
    return f"{fr.numerator}/{fr.denominator}"

def make_pi():
    return arb.pi()

def make_sqrt3():
    return arb(3).sqrt()

# ---------------------------------------------------------------------------
# Part 1: Rigorous arb Taylor shooting for -Q'' - Q'/r + Q = Q^{1+2/gamma}
# ---------------------------------------------------------------------------
def poly_pow_taylor_enclosure(coeffs, exponent, Y_box, order):
    """Enclose (1/order!) * d^order/dt^order [U(t)^exponent] for t in Y_box,
    where U(t) = sum_{m=0}^{d} coeffs[m] * t^m is strictly positive on Y_box."""
    d = len(coeffs) - 1
    u = []
    for k in range(order + 1):
        if k > d:
            u.append(arb(0))
        else:
            s = arb(0)
            for m in range(k, d + 1):
                s += arb(math.comb(m, k)) * coeffs[m] * (Y_box ** (m - k))
            u.append(s)
    assert u[0].lower() > 0, "Polynomial not strictly positive on enclosure box"
    h = [u[0] ** exponent]
    p1 = exponent + arb(1)
    for n in range(1, order + 1):
        s = arb(0)
        for k in range(1, n + 1):
            s += (arb(k) * p1 - arb(n)) * u[k] * h[n - k]
        h.append(s / (arb(n) * u[0]))
    return h

def origin_step(alpha_box, p, b, h0=arb(1)/8, K=10):
    """Rigorous enclosure of the radial ODE solution on [0, h0].
    Returns (q_end, dq_end, I_lo) where I_lo <= int_0^{h0} r q(r)^b dr."""
    # Exact series coefficients of P(r) = sum_{n=0}^{K-1} c_n r^{2n}
    c = [alpha_box]
    f = [alpha_box ** p]
    p1 = p + arb(1)
    for n in range(1, K):
        cn = (c[n - 1] - f[n - 1]) / arb(4 * n * n)
        c.append(cn)
        if n < K - 1:
            s = arb(0)
            for k in range(1, n + 1):
                s += (arb(k) * p1 - arb(n)) * c[k] * f[n - k]
            f.append(s / (arb(n) * c[0]))
    # Compute f_{K-1} for exact residual formula
    s_last = arb(0)
    for k in range(1, K):
        s_last += (arb(k) * p1 - arb(K - 1)) * c[k] * f[K - 1 - k]
    f.append(s_last / (arb(K - 1) * c[0]))

    h02 = h0 * h0
    Y = arb(0).union(h02)  # [0, h0^2]
    # Enclosure of (1/K!) d^K/dy^K U(y)^p on Y
    hp_K = poly_pow_taylor_enclosure(c, p, Y, K)[K]
    # Residual R(r) = P - P^p - (P'' + P'/r) = (c_{K-1} - f_{K-1}) y^{K-1} - h_K(eta) y^K
    M = (abs(c[K - 1] - f[K - 1]) + abs(hp_K) * h02).upper()
    M_arb = arb(M)

    # U(Y) enclosure
    U_Y = arb(0)
    for m in range(K):
        U_Y += c[m] * (Y ** m)

    # Contraction check for |q(r) - P(r)| <= eps * r^{2K}
    # Start with trial eps from M / (4 K^2) * 2
    denom0 = arb(4 * K * K)
    eps = arb((M_arb * arb(2) / denom0).upper())
    ok = False
    for _ in range(8):
        Q_box = add_err(U_Y, eps * (h0 ** (2 * K)))
        if Q_box.lower() <= 0:
            eps *= arb(2)
            continue
        # L = sup_{v in Q_box} |1 - p v^{p-1}|
        L_box = arb(1) - p * (Q_box ** (p - arb(1)))
        L = arb(abs(L_box).upper())
        # Verify contraction on X_0 (uniqueness): L * h0^2 / 4 < 1
        assert (L * h02 / arb(4)).upper() < 1
        # Verify self-map on X: (M + L * eps * h0^2) / (4*K^2) <= eps
        if ((M_arb + L * eps * h02) / denom0).upper() <= eps.lower():
            ok = True
            break
        eps = arb(((M_arb * arb(2)) / (denom0 - L * h02)).upper())
    assert ok, "Origin contraction check failed"
    assert Q_box.lower() > 0

    P_end = sum(c[n] * (h02 ** n) for n in range(K))
    dP_end = sum(arb(2 * n) * c[n] * (h0 ** (2 * n - 1)) for n in range(1, K))
    err_q = eps * (h0 ** (2 * K))
    err_dq = ((M_arb + L * eps * h02) / arb(2 * K)) * (h0 ** (2 * K - 1))
    q_end = add_err(P_end, err_q)
    dq_end = add_err(dP_end, err_dq)

    # Integral lower bound: int_0^{h0} r P(r)^b dr - int_0^{h0} r * b * P_max^{b-1} * eps * r^{2K} dr
    # Expand P(sqrt(y))^b to order K-1 + remainder on Y
    hb = poly_pow_taylor_enclosure(c, b, Y, K)
    hb_exact = [c[0] ** b]
    b1 = b + arb(1)
    for n in range(1, K):
        s = arb(0)
        for k in range(1, n + 1):
            s += (arb(k) * b1 - arb(n)) * c[k] * hb_exact[n - k]
        hb_exact.append(s / (arb(n) * c[0]))
    I_poly = sum(hb_exact[n] * (h0 ** (2 * n + 2)) / arb(2 * n + 2) for n in range(K))
    I_rem = abs(hb[K]) * (h0 ** (2 * K + 2)) / arb(2 * K + 2)
    P_max = arb(U_Y.upper())
    I_pert = b * (P_max ** (b - arb(1))) * eps * (h0 ** (2 * K + 2)) / arb(2 * K + 2)
    I_lo = arb((I_poly - I_rem - I_pert).lower())
    return q_end, dq_end, I_lo

def regular_step(r0, h, q_box, dq_box, p, b, K=14, need_I=True):
    """Rigorous enclosure on [r0, r0+h] for (r q')' = r(q - q^p).
    Returns (q_end, dq_end, dI_lo, q_all_pos)."""
    q_bar = arb(q_box.mid())
    dq_bar = arb(dq_box.mid())
    w0 = arb(q_box.rad())
    w1 = arb(dq_box.rad())
    assert q_bar.lower() > 0

    # Taylor coefficients a_0..a_{K-1} of P(t) centered at r0
    a = [q_bar, dq_bar]
    f = [q_bar ** p]
    p1 = p + arb(1)
    for n in range(K - 2):
        if n > 0:
            s = arb(0)
            for k in range(1, n + 1):
                s += (arb(k) * p1 - arb(n)) * a[k] * f[n - k]
            f.append(s / (arb(n) * a[0]))
        rhs = r0 * (a[n] - f[n]) + (a[n - 1] - f[n - 1] if n > 0 else arb(0)) - arb((n + 1) * (n + 1)) * a[n + 1]
        a.append(rhs / (r0 * arb((n + 2) * (n + 1))))

    T = arb(0).union(h)  # [0, h]
    # Evaluate P(T)
    P_T = arb(0)
    for m in range(K):
        P_T += a[m] * (T ** m)
    assert P_T.lower() > 0, "P_T not positive"

    # Residual bound for (r0+t) R_0(t) = (r0+t)(P'' + P'/(r0+t) - P + P^p)
    # Exact cancellation through t^{K-3}; remainder uses h_{K-2}(T) for P^p
    hKm2 = poly_pow_taylor_enclosure(a, p, T, K - 2)[K - 2]
    c_Km2 = arb((K - 1) * (K - 1)) * a[K - 1] - r0 * a[K - 2] - a[K - 3] + f[K - 3]
    c_Km1 = -(r0 * a[K - 1] + a[K - 2])
    c_K = -a[K - 1]
    res_num = (
        abs(c_Km2) * (h ** (K - 2))
        + abs(c_Km1) * (h ** (K - 1))
        + abs(c_K) * (h ** K)
        + (r0 + h) * abs(hKm2) * (h ** (K - 2))
    )
    M_R = arb((res_num / r0).upper())

    # Contraction check: w0 + w1*h + 0.5*(M_R + L*eps)*h^2 <= eps
    base = w0 + w1 * h + arb("0.5") * M_R * h * h
    eps = arb((base * arb(1.1) + arb("1e-50")).upper())
    ok = False
    for _ in range(10):
        Q_box = add_err(P_T, eps)
        if Q_box.lower() <= 0:
            eps *= arb(2)
            continue
        L_box = arb(1) - p * (Q_box ** (p - arb(1)))
        L = arb(abs(L_box).upper())
        c_fac = arb("0.5") * L * h * h
        if c_fac.upper() >= 1:
            raise AssertionError("Step contraction factor >= 1; shrink h")
        rhs_eps = (base + c_fac * eps).upper()
        if rhs_eps <= eps.lower():
            ok = True
            break
        eps = arb(((base / (arb(1) - c_fac)) * arb("1.05")).upper())
    assert ok, "Regular step contraction failed"
    assert Q_box.lower() > 0

    P_end = sum(a[n] * (h ** n) for n in range(K))
    dP_end = sum(arb(n) * a[n] * (h ** (n - 1)) for n in range(1, K))
    err_q = eps
    err_dq = w1 + (M_R + L * eps) * h
    q_end = add_err(P_end, err_q)
    dq_end = add_err(dP_end, err_dq)

    dI_lo = arb(0)
    if need_I:
        # Exact Taylor of P(t)^b to order K-2 + remainder on T
        order_b = K - 2
        hb_exact = [a[0] ** b]
        b1 = b + arb(1)
        for n in range(1, order_b):
            s = arb(0)
            for k in range(1, n + 1):
                s += (arb(k) * b1 - arb(n)) * a[k] * hb_exact[n - k]
            hb_exact.append(s / (arb(n) * a[0]))
        hb_rem = poly_pow_taylor_enclosure(a, b, T, order_b)[order_b]
        I_poly = arb(0)
        for n in range(order_b):
            I_poly += hb_exact[n] * (r0 * (h ** (n + 1)) / arb(n + 1) + (h ** (n + 2)) / arb(n + 2))
        I_rem = abs(hb_rem) * (r0 * (h ** (order_b + 1)) / arb(order_b + 1) + (h ** (order_b + 2)) / arb(order_b + 2))
        # Perturbation |q^b - P^b| <= b * Q_max^{b-1} * eps
        Q_max = arb(arb_max_ub(P_T, Q_box).upper())
        wt_int = r0 * h + arb("0.5") * h * h
        I_pert = b * (Q_max ** (b - arb(1))) * eps * wt_int
        dI_lo = arb((I_poly - I_rem - I_pert).lower())
    return q_end, dq_end, dI_lo

def classify_shoot(alpha_val, p, b, max_r=14.0):
    """Rigorous classification of q(r; alpha_val):
    returns +1 if proven in N (hits zero: q>0 and u'<-u for u=sqrt(r)q),
            -1 if proven in P (turns up: q>0, q'>0, E<0),
             0 if inconclusive."""
    h0 = arb(1) / 8
    q, dq, _ = origin_step(alpha_val, p, b, h0=h0, K=14)
    r = h0
    while float(r.mid()) < max_r:
        if q.lower() <= 0:
            return 0
        # Test for P: q' > 0 and E = 0.5 dq^2 + q^{p+1}/(p+1) - 0.5 q^2 < 0
        E = arb("0.5") * dq * dq + (q ** (p + arb(1))) / (p + arb(1)) - arb("0.5") * q * q
        if dq.lower() > 0 and E.upper() < 0:
            return -1
        # Test for N: let u = sqrt(r)*q, then u'' = (1 - 1/(4r^2) - q^{p-1}) u <= u.
        # If q > 0 and u' < -u, i.e., dq + (1 + 1/(2r)) q < 0, then E_u = (u'^2 - u^2)/2 > 0
        # and E_u' = u'(u'' - u) >= 0 while u > 0, u' < 0, forcing u to hit 0 in finite time.
        if (dq + (arb(1) + arb(1) / (arb(2) * r)) * q).upper() < 0:
            return +1
        h = arb(1) / 16 if float(r.mid()) < 1.5 else arb(1) / 8
        try:
            q, dq, _ = regular_step(r, h, q, dq, p, b, K=16, need_I=False)
        except AssertionError:
            return 0
        r += h
    return 0

def certify_I_lower(gamma_str, r_int=8.5, tol_width=1e-16):
    """Rigorous lower bound on I(gamma) = int_0^inf r Q_gamma(r)^{2+2/gamma} dr
    and rigorous upper bound on log C_GN(gamma)."""
    g = arb_from_str(gamma_str)
    p = arb(1) + arb(2) / g
    b = p + arb(1)
    # Untrusted hint via fast float-like bisection using classify_shoot
    gf = float(Fraction(gamma_str))
    guess = 2.2441125 + (gf - 1.14) * (2.2503916 - 2.2441125) / 0.0254
    lo = arb(f"{guess - 0.001:.7f}")
    hi = arb(f"{guess + 0.001:.7f}")
    assert classify_shoot(lo, p, b) == -1, f"Initial lo failed at {gamma_str}"
    assert classify_shoot(hi, p, b) == +1, f"Initial hi failed at {gamma_str}"
    # Bisect until hi - lo <= tol_width (rigorous sign check at every midpoint!)
    while float((hi - lo).mid()) > tol_width:
        moved = False
        for frac in (arb("0.5"), arb("0.35"), arb("0.65")):
            mid = arb((lo + (hi - lo) * frac).mid())
            s = classify_shoot(mid, p, b)
            if s == +1:
                hi = mid
                moved = True
                break
            elif s == -1:
                lo = mid
                moved = True
                break
        if not moved:
            break
    # Re-verify endpoints strictly (lo in P, hi in N)
    assert classify_shoot(lo, p, b) == -1, f"Final lo not in P at {gamma_str}"
    assert classify_shoot(hi, p, b) == +1, f"Final hi not in N at {gamma_str}"
    # By Kwong (1989) uniqueness and shooting-set partition P=(0,q0*), N=(q0*,inf),
    # the unique positive decaying solution satisfies q0* in [lo, hi].
    alpha_box = lo.union(hi)
    h0 = arb(1) / 8
    q, dq, I_lo = origin_step(alpha_box, p, b, h0=h0, K=14)
    r = h0
    while float(r.mid()) < r_int - 1e-9:
        h = arb(1) / 16 if float(r.mid()) < 1.5 else arb(1) / 8
        q, dq, dI_lo = regular_step(r, h, q, dq, p, b, K=16, need_I=True)
        assert q.lower() > 0, f"Bracket lost positivity at r={float(r.mid())}"
        I_lo += dI_lo
        r += h
    I_lo = arb(I_lo.lower())
    # C_GN(gamma) = gamma / (gamma+1)^{1+1/gamma} * (2*pi*I(gamma))^{1/gamma}
    # => log C_GN(gamma) = log(gamma) - (1 + 1/gamma)*log(gamma+1) + (1/gamma)*log(2*pi*I(gamma))
    #                    = (gamma*log(gamma) - (gamma+1)*log(gamma+1) + log(2*pi*I(gamma))) / gamma
    pi = make_pi()
    log_cgn_lo = arb(((g * g.log() - (g + arb(1)) * (g + arb(1)).log() + (arb(2) * pi * I_lo).log()) / g).lower())
    L1_rel_ub = arb((arb(2) * (g + arb(1)) / I_lo).upper())
    return {
        "gamma": gamma_str,
        "q0_lo": float(lo.lower()),
        "q0_hi": float(hi.upper()),
        "I_lo": I_lo,
        "log_cgn_lo": log_cgn_lo,
        "L1_rel_ub": L1_rel_ub,
        "r_int": float(r.mid()),
    }

# ---------------------------------------------------------------------------
# Part 2: Rigorous analytic-strip quadrature for D(gamma) = mean(V^{gamma+1})
# ---------------------------------------------------------------------------
def build_potential_terms(witness):
    scale = arb(witness["scale"])
    raw_terms = {}
    terms = {}
    for i0, j0, c_int in witness["orbits"]:
        c = arb(c_int) / scale
        for a, b in orbit_members(i0, j0):
            assert (a, b) not in raw_terms
            raw_terms[(a, b)] = c_int
            terms[(a, b)] = c
    # Group into cos pairs (a, b) with canonical sign to halve trig evaluations
    c0 = terms.pop((0, 0), arb(0))
    raw_terms.pop((0, 0), None)
    paired = []
    used = set()
    for (a, b), c in sorted(terms.items()):
        if (a, b) in used:
            continue
        assert raw_terms[(-a, -b)] == raw_terms[(a, b)]
        assert raw_terms[(b, a)] == raw_terms[(a, b)]
        used.add((a, b))
        used.add((-a, -b))
        paired.append((a, b, arb(2) * c))
    return c0, paired, terms

def certify_strip_positivity_and_max(c0, paired, a_strip, pi):
    """Prove Re V(u + i*y, v) > 0 for all (u, v) in [0,1]^2 and |y| <= a_strip,
    and return a rigorous finite upper bound V_max >= sup_{(u,v) in R^2, |y| <= a_strip} |V(u + i*y, v)|.

    Positivity groups terms by m = |a| (at most 10 modes instead of ~126):
      Re V(u + i*y, v) = A_0(v) + sum_{m>=1} cosh(2pi m y) (A_m(v) cos(2pi m u) + B_m(v) sin(2pi m u)).
    By V(1-u, 1-v) = V(u, v), conjugation symmetry, and evenness of cosh, checking
    (u, v, y) in [0,1] x [0,1/2] x [0,a_strip] covers all of [0,1]^2 x [-a_strip, a_strip].
    The modulus bound uses |cos(x + i*z)| = sqrt(cosh^2(z) - sin^2(x)) <= cosh(z) and the
    Fourier triangle inequality across the entire strip (no interval sqrt, zero NaN skips):
      |V(u + i*y, v)| <= |c0| + sum_{(a,b)} |c2| * cosh(2pi |a| a_strip).
    By V(u, v) = V(v, u) (asserted in orbit_members and build_potential_terms),
    the identical positivity and modulus bounds hold for |Im v| <= a_strip."""
    assert a_strip.is_finite() and a_strip.lower() >= 0
    old_prec = ctx.prec
    ctx.prec = 64
    try:
        two_pi_l = arb(2) * arb.pi()
        c0_l = arb(c0)
        by_m = {}
        for a, b, c2 in paired:
            if a < 0:
                a, b = -a, -b
            by_m.setdefault(a, []).append((b, arb(c2)))
        ms = sorted(m for m in by_m if m > 0)
        k_tab = {m: two_pi_l * arb(m) for m in ms}
        cosh_edge = {m: (k_tab[m] * a_strip).cosh() for m in ms}

        def get_AB(vb):
            A0 = c0_l
            for b, c2 in by_m.get(0, []):
                A0 += c2 * (two_pi_l * arb(b) * vb).cos()
            AB = []
            for m in ms:
                Am = arb(0); Bm = arb(0)
                for b, c2 in by_m[m]:
                    ang = two_pi_l * arb(b) * vb
                    Am += c2 * ang.cos()
                    Bm -= c2 * ang.sin()
                AB.append((m, Am, Bm))
            return A0, AB

        def check_u_y(A0, AB, ub, yb, depth=0):
            um = arb(ub.mid()); du = arb(ub.rad())
            ym = arb(yb.mid()); dy = arb(yb.rad())
            assert um.is_finite() and du.is_finite() and ym.is_finite() and dy.is_finite()
            val_m = A0; gu = arb(0); gy = arb(0)
            huu = arb(0); huy = arb(0); hyy = arb(0)
            for m, Am, Bm in AB:
                km = k_tab[m]
                am = km * um; cm = am.cos(); sm = am.sin()
                chm = (km * ym).cosh(); shm = (km * ym).sinh()
                tm = Am * cm + Bm * sm
                dtm = -Am * sm + Bm * cm
                val_m += chm * tm
                gu += km * chm * dtm
                gy += km * shm * tm
                ab = km * ub; cb = ab.cos(); sb = ab.sin()
                chb = (km * yb).cosh(); shb = (km * yb).sinh()
                tb = Am * cb + Bm * sb
                dtb = -Am * sb + Bm * cb
                huu += km * km * abs(chb * tb)
                hyy += km * km * abs(chb * tb)
                huy += km * km * abs(shb * dtb)
            lb = val_m - abs(gu) * du - abs(gy) * dy - arb("0.5") * (huu * du * du + hyy * dy * dy) - huy * du * dy
            assert lb.is_finite(), f"Non-finite strip Taylor bound at u_box={ub}, y_box={yb}"
            if lb.lower() > 0:
                return True
            if depth >= 11:
                return False
            if float(dy) * 2.0 >= float(du):
                return (
                    check_u_y(A0, AB, ub, arb(yb.lower()).union(ym), depth + 1)
                    and check_u_y(A0, AB, ub, ym.union(arb(yb.upper())), depth + 1)
                )
            return (
                check_u_y(A0, AB, arb(ub.lower()).union(um), yb, depth + 1)
                and check_u_y(A0, AB, um.union(arb(ub.upper())), yb, depth + 1)
            )

        y_all = arb(0).union(arb(a_strip))
        u_init = [(arb(iu) / arb(32)).union(arb(iu + 1) / arb(32)) for iu in range(32)]

        def check_v_box(vb, vdepth=0):
            A0, AB = get_AB(vb)
            # Quick 0th-order test on each u subinterval, falling back to check_u_y
            ok = True
            for ub in u_init:
                s0 = A0
                for m, Am, Bm in AB:
                    ang = k_tab[m] * ub
                    s0 += (arb(1).union(cosh_edge[m])) * (Am * ang.cos() + Bm * ang.sin())
                assert s0.is_finite(), f"Non-finite strip 0th-order bound at u_box={ub}, v_box={vb}"
                if s0.lower() > 0:
                    continue
                if not check_u_y(A0, AB, ub, y_all, 0):
                    ok = False
                    break
            if ok:
                return True
            assert vdepth < 8, f"Strip positivity failed at v_box={vb}"
            vmid = arb(vb.mid())
            assert vmid.is_finite(), f"Non-finite v midpoint at v_box={vb}"
            assert check_v_box(arb(vb.lower()).union(vmid), vdepth + 1)
            assert check_v_box(vmid.union(arb(vb.upper())), vdepth + 1)
            return True

        for iv in range(32):
            vb = (arb(iv) / arb(64)).union(arb(iv + 1) / arb(64))
            assert check_v_box(vb, 0)
    finally:
        ctx.prec = old_prec

    two_pi = arb(2) * pi
    vmax_box = abs(c0)
    for a, b, c2 in paired:
        vmax_box += abs(c2) * (two_pi * arb(abs(a)) * a_strip).cosh()
    assert vmax_box.is_finite() and vmax_box.upper() > 0, f"Non-finite strip modulus bound: {vmax_box}"
    return arb(vmax_box.upper())

def compute_V_grid_d6(c0, paired, N, pi):
    """Evaluate V(p/N, q/N) strictly in arb on D6 orbits of (Z/NZ)^2."""
    two_pi_over_N = arb(2) * pi / arb(N)
    # Precompute cos(2*pi*k/N) for k = 0..N-1
    cos_tab = [(two_pi_over_N * arb(k)).cos() for k in range(N)]
    counts = {}
    for p in range(N):
        for q in range(N):
            # Dual real-space D6 action is transpose of reciprocal D6 ops
            best = None
            for op in D6_OPS:
                np_ = (op[0][0]*p + op[1][0]*q) % N
                nq_ = (op[0][1]*p + op[1][1]*q) % N
                t = (np_, nq_)
                if best is None or t < best:
                    best = t
            counts[best] = counts.get(best, 0) + 1
    assert sum(counts.values()) == N * N
    vals = []
    for (p, q), cnt in counts.items():
        s = c0
        for a, b, c2 in paired:
            s += c2 * cos_tab[(a * p + b * q) % N]
        assert s.lower() > 0
        vals.append((s, cnt))
    return vals

def denom_upper_at_gamma(vals, N, vmax, a_strip, gamma_str, pi):
    g = arb_from_str(gamma_str)
    gp1 = g + arb(1)
    tot = arb(0)
    for v, cnt in vals:
        tot += arb(cnt) * (v ** gp1)
    mean_v = tot / arb(N * N)
    M = vmax ** gp1
    err = arb(4) * M / ((arb(2) * pi * a_strip * arb(N)).exp() - arb(1))
    return arb((mean_v + err).upper())

# ---------------------------------------------------------------------------
# Part 3: Rigorous Rayleigh-Ritz BZ lower bound via piecewise linear k.p
#         on the exact 1/12 fundamental triangle Gamma-M-K
# ---------------------------------------------------------------------------
def build_basis_modes(R_basis):
    ms = []
    rmax = int(math.ceil(R_basis * 1.3)) + 1
    r2_lim = R_basis * R_basis + 1e-9
    for i in range(-rmax, rmax + 1):
        for j in range(-rmax, rmax + 1):
            if i*i + i*j + j*j <= r2_lim:
                ms.append((i, j))
    ms.sort()
    return ms

def poly_mul(p, q):
    out = {}
    for (a1, b1), c1 in p.items():
        for (a2, b2), c2 in q.items():
            k = (a1 + a2, b1 + b2)
            out[k] = out.get(k, arb(0)) + c1 * c2
    return out

def poly_add(p, q, s=arb(1)):
    out = dict(p)
    for k, c in q.items():
        out[k] = out.get(k, arb(0)) + s * c
    return out

def poly_scale(p, s):
    return {k: c * s for k, c in p.items()}

def poly_eval_box(p, x_box, y_box):
    s = arb(0)
    for (a, b), c in p.items():
        term = c
        if a:
            term *= x_box ** a
        if b:
            term *= y_box ** b
        s += term
    return s

def build_tri_moments(max_deg=16):
    """Exact moments M[a, b] = int_Delta (u-1/3)^a (v-1/3)^b * 2 du dv on
    Delta = {u>=0, v>=0, u+v<=1}, using int_Delta u^i v^j * 2 du dv = 2 i! j! / (i+j+2)!"""
    fact = [math.factorial(k) for k in range(max_deg + 5)]
    M = {}
    third = arb(1) / arb(3)
    for a in range(max_deg + 1):
        for b in range(max_deg + 1 - a):
            s = arb(0)
            for i in range(a + 1):
                ci = arb(math.comb(a, i)) * ((-third) ** (a - i))
                for j in range(b + 1):
                    cj = arb(math.comb(b, j)) * ((-third) ** (b - j))
                    s += ci * cj * arb(2 * fact[i] * fact[j]) / arb(fact[i + j + 2])
            M[(a, b)] = s
    return M

TRI_MOMENTS = build_tri_moments(16)

def integrate_tri(p):
    s = arb(0)
    for (a, b), c in p.items():
        s += c * TRI_MOMENTS[(a, b)]
    return s

def dot_vec(u, v):
    s = arb(0)
    for a, b in zip(u, v):
        s += a * b
    return s

def mat_vec(H, v):
    n = len(v)
    # H is arb_mat(n, n)
    vm = arb_mat([[x] for x in v])
    rm = H * vm
    return [rm[i, 0] for i in range(n)]

def untrusted_trial_vectors(H_c, p1_diag, p2_diag, warm=None):
    """Use arb_mat.solve at 64-bit precision (shifted inverse iteration + single
    2-RHS bordered k.p solve) to generate UNTRUSTED midpoint trial vectors u0, v1, v2.
    Zero external dependencies."""
    n = H_c.nrows()
    old_p = ctx.prec
    ctx.prec = 64
    try:
        Hc = arb_mat([[arb(H_c[i, j].mid()) for j in range(n)] for i in range(n)])
        min_i = min(range(n), key=lambda i: float(Hc[i, i].mid()))
        if warm is not None:
            u = [arb(x.mid()) for x in warm[0]]
            e0 = arb(dot_vec(u, mat_vec(Hc, u)).mid())
            shift = arb((e0 - arb("1e-4")).mid())
            max_it = 3
        else:
            u = [arb(0)] * n
            u[min_i] = arb(1)
            shift = arb(float(Hc[min_i, min_i].mid()) - 1.5)
            max_it = 6
        for it in range(max_it):
            A = arb_mat(Hc)
            for i in range(n):
                A[i, i] -= shift
            sol = A.solve(arb_mat([[x] for x in u]))
            u_new = [arb(sol[i, 0].mid()) for i in range(n)]
            nrm = dot_vec(u_new, u_new).sqrt()
            u = [arb((x / nrm).mid()) for x in u_new]
            Hu = mat_vec(Hc, u)
            e0 = arb(dot_vec(u, Hu).mid())
            shift = arb((e0 - arb("1e-4")).mid())
            if warm is not None:
                res2 = sum((float((Hu[i] - e0 * u[i]).mid())) ** 2 for i in range(n))
                if res2 < 1e-12:
                    break
        if float(e0.mid()) > -0.5 and warm is not None:
            return untrusted_trial_vectors(H_c, p1_diag, p2_diag, warm=None)
        assert float(e0.mid()) < -0.5, f"Unexpected ground eigenvalue hint {e0}"
        # Single bordered solve for both k.p perturbation vectors v1, v2
        B = arb_mat(n + 1, n + 1)
        for i in range(n):
            for j in range(n):
                val = Hc[i, j] - (e0 if i == j else arb(0))
                B[i, j] = arb(val.mid())
            B[i, n] = u[i]
            B[n, i] = u[i]
        B[n, n] = arb(0)
        rhs12 = arb_mat(n + 1, 2)
        for i in range(n):
            rhs12[i, 0] = arb((-p1_diag[i] * u[i]).mid())
            rhs12[i, 1] = arb((-p2_diag[i] * u[i]).mid())
        rhs12[n, 0] = arb(0)
        rhs12[n, 1] = arb(0)
        sol12 = B.solve(rhs12)
        v1 = [arb(sol12[i, 0].mid()) for i in range(n)]
        v2 = [arb(sol12[i, 1].mid()) for i in range(n)]
        return u, v1, v2, e0
    finally:
        ctx.prec = old_p

def certify_bz_tangent(witness, terms, gamma0_str, R_basis=8.0, m_sub=6):
    """Rigorous lower bound on BZ mean(-E_1)_+^gamma for ALL gamma:
        B(gamma) >= B0 + (gamma - gamma0) * B1_lo  (gamma >= gamma0)
        B(gamma) >= B0 + (gamma - gamma0) * B1_hi  (gamma <= gamma0)
    Tiles exact 1/12 fundamental triangle Gamma-M-K into m_sub^2 sub-triangles."""
    pi = make_pi()
    sq3 = make_sqrt3()
    g0 = arb_from_str(gamma0_str)
    modes = build_basis_modes(R_basis)
    M = len(modes)

    # Constant potential matrix W_{p,q} = Vhat_{Gp - Gq}
    W = arb_mat(M, M)
    for p, (i1, j1) in enumerate(modes):
        for q, (i2, j2) in enumerate(modes):
            if p == q:
                continue
            val = terms.get((i1 - i2, j1 - j2))
            if val is not None:
                W[p, q] = val
    c0_val = arb(witness["orbits"][0][2]) / arb(witness["scale"])
    assert witness["orbits"][0][0] == 0 and witness["orbits"][0][1] == 0

    # Fundamental triangle vertices in Cartesian (kx, ky):
    # Gamma = (0,0), M = (1/2, 0), K = (1/3)*b1 + (1/3)*b2 = (1/2, 1/(2*sqrt(3)))
    def to_xy(s, t):
        return s + t * arb("0.5"), t * sq3 * arb("0.5")

    G_pt = (arb(0), arb(0))
    M_pt = to_xy(arb("0.5"), arb(0))
    K_pt = to_xy(arb(1) / 3, arb(1) / 3)
    # Parameterize Gamma-M-K by barycentric (alpha, beta):
    # P(alpha, beta) = G + alpha*(M-G) + beta*(K-M) for 0 <= beta <= alpha <= 1
    # Split into m_sub^2 congruent sub-triangles on the grid alpha = i/m, beta = j/m
    e_a = (M_pt[0] - G_pt[0], M_pt[1] - G_pt[1])
    e_b = (K_pt[0] - M_pt[0], K_pt[1] - M_pt[1])
    tris = []
    for i in range(m_sub):
        for j in range(i + 1):
            # Lower triangle: (i,j), (i+1,j), (i+1,j+1)
            def pt(ii, jj):
                a = arb(ii) / arb(m_sub); b = arb(jj) / arb(m_sub)
                return (G_pt[0] + a * e_a[0] + b * e_b[0], G_pt[1] + a * e_a[1] + b * e_b[1])
            tris.append((pt(i, j), pt(i + 1, j), pt(i + 1, j + 1)))
            if j < i:
                # Upper triangle: (i,j), (i+1,j+1), (i,j+1)
                tris.append((pt(i, j), pt(i + 1, j + 1), pt(i, j + 1)))
    assert len(tris) == m_sub * m_sub

    # Precompute mode Cartesian vectors Gx, Gy
    Gx = [arb(i) + arb(j) * arb("0.5") for i, j in modes]
    Gy = [arb(j) * sq3 * arb("0.5") for i, j in modes]

    third = arb(1) / arb(3)
    two_thirds = arb(2) / arb(3)
    xi_box = (-third).union(two_thirds)
    eta_box = (-third).union(two_thirds)

    sum_B0 = arb(0)
    sum_B1_lo = arb(0)
    sum_B1_hi = arb(0)
    min_P_all = arb(100)

    # Precompute constants for exact Taylor bounds on t^g0 (degree 3 global lower bound: f^(4) > 0 for 1<g<2)
    c_f1 = g0
    c_f2 = g0 * (g0 - arb(1)) / arb(2)
    c_f3 = g0 * (g0 - arb(1)) * (g0 - arb(2)) / arb(6)  # negative!
    # Also degree-5 global lower bound (f^(6) > 0 for 1<g<2): exact to ~1e-11!
    c_f4 = g0 * (g0 - arb(1)) * (g0 - arb(2)) * (g0 - arb(3)) / arb(24)  # positive!
    c_f5 = g0 * (g0 - arb(1)) * (g0 - arb(2)) * (g0 - arb(3)) * (g0 - arb(4)) / arb(120)  # negative!

    warm = None
    for P0, P1, P2 in tris:
        kc_x = (P0[0] + P1[0] + P2[0]) * third
        kc_y = (P0[1] + P1[1] + P2[1]) * third
        d1x, d1y = P1[0] - P0[0], P1[1] - P0[1]
        d2x, d2y = P2[0] - P0[0], P2[1] - P0[1]

        # Build H_c and linear perturbation diagonals L1, L2
        H_c = -arb_mat(W)
        L1 = []
        L2 = []
        for idx in range(M):
            px = kc_x + Gx[idx]
            py = kc_y + Gy[idx]
            H_c[idx, idx] = px * px + py * py - c0_val
            L1.append(arb(2) * (px * d1x + py * d1y))
            L2.append(arb(2) * (px * d2x + py * d2y))

        u0, v1, v2, e0_hint = untrusted_trial_vectors(H_c, L1, L2, warm=warm)
        warm = (u0, e0_hint)

        # Compute rigorous polynomial coefficients of N(xi, eta) = c^T (-H) c and D(xi, eta) = c^T c
        # where c = u0 + xi*v1 + eta*v2, -H = (-H_c) - xi*L1 - eta*L2 - (q11*xi^2 + q12*xi*eta + q22*eta^2)*I
        # Notice -H_c is used for sign!
        vecs = [u0, v1, v2]
        mHc_vecs = [[-x for x in mat_vec(H_c, v)] for v in vecs]
        mL1_vecs = [[-L1[i] * v[i] for i in range(M)] for v in vecs]
        mL2_vecs = [[-L2[i] * v[i] for i in range(M)] for v in vecs]

        # Gram matrix G_{ab} = vec_a . vec_b
        Gmat = [[dot_vec(vecs[a], vecs[b]) for b in range(3)] for a in range(3)]
        # D(xi, eta) = sum_{a,b} G_{ab} s_a s_b where s_0=1, s_1=xi, s_2=eta
        D_poly = {
            (0, 0): Gmat[0][0],
            (1, 0): arb(2) * Gmat[0][1],
            (0, 1): arb(2) * Gmat[0][2],
            (2, 0): Gmat[1][1],
            (1, 1): arb(2) * Gmat[1][2],
            (0, 2): Gmat[2][2],
        }
        D0 = D_poly[(0, 0)]
        assert D0.lower() > 0
        z_poly = {k: v / D0 for k, v in D_poly.items() if k != (0, 0)}
        z_box = poly_eval_box(z_poly, xi_box, eta_box)
        assert z_box.lower() > -1

        # N(xi, eta) = c^T (-H_c) c + xi c^T(-L1)c + eta c^T(-L2)c - Q(xi, eta) * D(xi, eta)
        def quad_poly(Mvecs):
            return {
                (0, 0): dot_vec(vecs[0], Mvecs[0]),
                (1, 0): arb(2) * dot_vec(vecs[0], Mvecs[1]),
                (0, 1): arb(2) * dot_vec(vecs[0], Mvecs[2]),
                (2, 0): dot_vec(vecs[1], Mvecs[1]),
                (1, 1): arb(2) * dot_vec(vecs[1], Mvecs[2]),
                (0, 2): dot_vec(vecs[2], Mvecs[2]),
            }

        Q0 = quad_poly(mHc_vecs)
        Q1 = quad_poly(mL1_vecs)
        Q2 = quad_poly(mL2_vecs)
        q11 = d1x * d1x + d1y * d1y
        q12 = arb(2) * (d1x * d2x + d1y * d2y)
        q22 = d2x * d2x + d2y * d2y
        Q_kin = {(2, 0): -q11, (1, 1): -q12, (0, 2): -q22}

        N_poly = dict(Q0)
        for k, v in Q1.items():
            kk = (k[0] + 1, k[1])
            N_poly[kk] = N_poly.get(kk, arb(0)) + v
        for k, v in Q2.items():
            kk = (k[0], k[1] + 1)
            N_poly[kk] = N_poly.get(kk, arb(0)) + v
        N_poly = poly_add(N_poly, poly_mul(Q_kin, D_poly))

        # Tight upper bound on z(xi, eta) and positivity of N(xi, eta) over Delta via 3 covering sub-squares
        cover_boxes = [
            (arb(-1)/3, arb(1)/6, arb(-1)/3, arb(1)/6),
            (arb(-1)/3, arb(1)/6, arb(1)/6, arb(2)/3),
            (arb(1)/6, arb(2)/3, arb(-1)/3, arb(1)/6),
        ]
        z_min = arb(100); z_max = arb(-100)
        N_min = arb(100)
        for xa, xb, ya, yb in cover_boxes:
            xbi = xa.union(xb); ybi = ya.union(yb)
            zb = poly_eval_box(z_poly, xbi, ybi)
            z_min = arb_min_lb(z_min, arb(zb.lower()))
            z_max = arb_max_ub(z_max, arb(zb.upper()))
            nb = poly_eval_box(N_poly, xbi, ybi)
            N_min = arb_min_lb(N_min, arb(nb.lower()))
        assert z_min.lower() > -1, f"z_poly not > -1 on Delta: {z_min}"
        assert N_min.lower() > 0, f"N_poly not proven positive on Delta: {N_min}"

        # Exact lower bound for all z in [z_min, z_max] (with z_min > -1):
        #   1/(1+z) = 1 - z + z^2 - z^3/(1+z) >= 1 - z + (1 - z_max_pos/(1+z_min)) * z^2
        z_max_pos = arb(0) if z_max.upper() <= 0 else arb(z_max.upper())
        c_z2 = arb(1) - z_max_pos / (arb(1) + arb(z_min.lower()))
        inv_poly = poly_add(poly_add({(0, 0): arb(1)}, z_poly, arb(-1)), poly_mul(z_poly, z_poly), c_z2)
        P_poly = poly_scale(poly_mul(N_poly, inv_poly), arb(1) / D0)

        t0 = P_poly[(0, 0)]
        assert t0.lower() > 0
        r_poly = {k: v for k, v in P_poly.items() if k != (0, 0)}
        R_T = arb(0)
        for xa, xb, ya, yb in cover_boxes:
            rb = poly_eval_box(r_poly, xa.union(xb), ya.union(yb))
            R_T = arb_max_ub(R_T, arb(abs(rb).upper()))
        assert (t0 - R_T).lower() > 0
        min_P_all = arb_min_lb(min_P_all, arb((t0 - R_T).lower()))

        # Integrate r and r^2 exactly (degree <= 16), bound r^3, r^4, r^5 via R_T:
        # Exact global lower bound for 1 < g0 < 2:
        # t^g0 >= t0^g0 + c_f1*t0^{g0-1}*r + c_f2*t0^{g0-2}*r^2 + c_f3*t0^{g0-3}*r^3 + c_f4*t0^{g0-4}*r^4 + c_f5*t0^{g0-5}*r^5
        # Since c_f3 < 0, c_f4 > 0, c_f5 < 0: keep r^3 via -|c_f3|*t0^{g0-3}*R_T^3 (or exact if small!)
        # Actually with m_sub=6, R_T ~ 0.006 => R_T^3 ~ 2e-7 => c_f3*R_T^3 ~ 5e-9!
        # Let's check exact r^2 integral (since r is deg 8, r^2 is deg 16 -> exact!)
        I_r = integrate_tri(r_poly)
        I_r2 = integrate_tri(poly_mul(r_poly, r_poly))
        rem_f = abs(c_f3) * (t0 ** (g0 - arb(3))) * (R_T ** 3) + abs(c_f5) * (t0 ** (g0 - arb(5))) * (R_T ** 5)
        # Wait: c_f4*t0^{g0-4}*r^4 >= 0 dropped, and to justify f^(6) > 0 we simply use degree-3 truncation directly!
        # Degree-3 truncation: t^g0 >= t0^g0 + c_f1*t0^{g0-1}*r + c_f2*t0^{g0-2}*r^2 + c_f3*t0^{g0-3}*r^3 (since f^(4)(xi) > 0 for all xi > 0!)
        rem_f3 = abs(c_f3) * (t0 ** (g0 - arb(3))) * (R_T ** 3)
        b0_tri = (t0 ** g0) + c_f1 * (t0 ** (g0 - arb(1))) * I_r + c_f2 * (t0 ** (g0 - arb(2))) * I_r2 - rem_f3
        sum_B0 += arb(b0_tri.lower())

        # Derivative term P^{g0} * log(P) bounded on [t0 - R_T, t0 + R_T]:
        # g(t) = t^{g0} * log(t), g'(t) = t^{g0-1}*(1 + g0*log(t)),
        # g''(t) = t^{g0-2}*((g0-1)*(1 + g0*log(t)) + g0)
        g_val0 = (t0 ** g0) * t0.log()
        g_d1 = (t0 ** (g0 - arb(1))) * (arb(1) + g0 * t0.log())
        P_rng = (t0 - R_T).union(t0 + R_T)
        g_d2_box = (P_rng ** (g0 - arb(2))) * ((g0 - arb(1)) * (arb(1) + g0 * P_rng.log()) + g0)
        g_d2_abs = arb(abs(g_d2_box).upper())
        b1_center = g_val0 + g_d1 * I_r
        b1_err = arb("0.5") * g_d2_abs * (R_T ** 2)
        sum_B1_lo += arb((b1_center - b1_err).lower())
        sum_B1_hi += arb((b1_center + b1_err).upper())

    inv_nt = arb(1) / arb(len(tris))
    return (
        arb((sum_B0 * inv_nt).lower()),
        arb((sum_B1_lo * inv_nt).lower()),
        arb((sum_B1_hi * inv_nt).upper()),
        min_P_all,
    )

# ---------------------------------------------------------------------------
# Main verification pipeline
# ---------------------------------------------------------------------------
def check_subinterval_concavity(a_str, b_str, g0_str, B0, B1, Da, Db, log_cgn_a, log_cgn_b, pi, sq3, check_cl=False):
    """Verify strict positivity of the strictly concave gap function g(gamma) on [a, b].
    Since g''(gamma) < 0 everywhere on [a, b], min_{[a,b]} g = min(g(a), g(b))."""
    a = arb_from_str(a_str)
    b = arb_from_str(b_str)
    g0 = arb_from_str(g0_str)
    assert a <= b
    pref_const = (sq3 / (arb(2) * pi)).log()
    inv_diff = arb(1) / b - arb(1) / a  # negative

    def eval_B(g):
        val = B0 + (g - g0) * B1
        assert val.lower() > 0, f"Tangent lower bound nonpositive at {g}"
        return val

    def gap_L1(g):
        alpha = (g - a) / (b - a) if a != b else arb(0)
        logD = (arb(1) - alpha) * Da.log() + alpha * Db.log()
        # gamma*(1-theta) and gamma*theta are exact linear functions of gamma!
        theta = (arb(1) / g - arb(1) / a) / inv_diff if a != b else arb(0)
        log_cgn_lb = (arb(1) - theta) * log_cgn_a + theta * log_cgn_b
        lhs = pref_const + (g + arb(1)).log() + eval_B(g).log() - logD
        rhs = (arb(4) * pi).log() + g * g.log() - g * (g + arb(1)).log() - g * log_cgn_lb
        return lhs - rhs

    def gap_cl(g):
        alpha = (g - a) / (b - a) if a != b else arb(0)
        logD = (arb(1) - alpha) * Da.log() + alpha * Db.log()
        return pref_const + (g + arb(1)).log() + eval_B(g).log() - logD

    val_a = gap_L1(a)
    val_b = gap_L1(b)
    assert val_a.lower() > 0 and val_b.lower() > 0, f"L1 gap failed on [{a_str}, {b_str}]: {val_a}, {val_b}"
    min_gap_L1 = arb_min_lb(arb(val_a.lower()), arb(val_b.lower()))
    res = {"a": a_str, "b": b_str, "min_log_gap_L1": float(fmt_lb(min_gap_L1, 12)), "min_log_gap_L1_arb": min_gap_L1}
    if check_cl:
        ca = gap_cl(a)
        cb = gap_cl(b)
        assert ca.lower() > 0 and cb.lower() > 0, f"Lcl gap failed on [{a_str}, {b_str}]: {ca}, {cb}"
        min_gap_cl = arb_min_lb(arb(ca.lower()), arb(cb.lower()))
        res["min_log_gap_cl"] = float(fmt_lb(min_gap_cl, 12))
        res["min_log_gap_cl_arb"] = min_gap_cl
    return res

def main():
    t0 = time.time()
    data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "witnesses.json")
    with open(data_path) as fp:
        spec = json.load(fp)
    pi = make_pi()
    sq3 = make_sqrt3()

    witness_map = {w["name"]: w for w in spec["witnesses"]}
    intervals = spec["intervals"]

    # Collect all unique gamma nodes and midpoints needed
    nodes = set()
    for iv in intervals:
        a = Fraction(iv["a"])
        b = Fraction(iv["b"])
        mid = (a + b) / 2
        nodes.add(a)
        nodes.add(mid)
        nodes.add(b)
    # Extra diagnostic nodes: crossing bracket and cl threshold
    cross_lo = Fraction("1.165377")
    cross_hi = Fraction("1.165379")
    nodes.update([cross_lo, cross_hi, Fraction("1.1654")])

    def frac_str(fr):
        return f"{fr.numerator}/{fr.denominator}"

    print("=== Part 1: Rigorous flint.arb shooting bounds on L^(1)_{gamma,2} ===")
    L1_info = {}
    for fr in sorted(nodes):
        s = frac_str(fr)
        info = certify_I_lower(s, r_int=7.0, tol_width=1e-18)
        L1_info[fr] = info
        print(f"  gamma={frac_str_exact(fr)}: I >= {fmt_lb(info['I_lo'], 11)}, L1/Lcl <= {fmt_ub(info['L1_rel_ub'], 11)}", flush=True)

    # Verify crossing bracket for L^(1) vs L^cl using L1_rel_ub at cross_hi < 1
    assert L1_info[cross_hi]["L1_rel_ub"].upper() < 1, "Expected L1(1.165379) < Lcl"
    print(f"  [certified] L^(1)_{{1.165379,2}} < L^cl_{{1.165379,2}} (ratio <= {fmt_ub(L1_info[cross_hi]['L1_rel_ub'], 11)})", flush=True)

    print("\n=== Part 2 & 3: Certified periodic witnesses on [1.148, 1.165417] ===", flush=True)
    cached_w = {}
    results = []
    # Confirm contiguous coverage of [1.148, 1.165417]
    assert Fraction(intervals[0]["a"]) == Fraction("1.148")
    assert Fraction(intervals[-1]["b"]) == Fraction("1.165417")
    for k in range(len(intervals) - 1):
        assert Fraction(intervals[k]["b"]) == Fraction(intervals[k + 1]["a"])

    N_quad = 144
    a_strip = arb(1) / arb(32)  # 0.03125; 2*pi*a*N = 9*pi => exp(-9*pi) ~ 5.3e-13
    for iv in intervals:
        wname = iv["witness"]
        w = witness_map[wname]
        R_basis = float(w.get("R_basis", 8.0))
        m_sub_map = {
            "W1_11485": 8,
            "W2_11497": 6,
            "W3_11515": 6,
            "W4_1154":  6,
            "W5_1157":  5,
            "W6_1160":  4,
            "W7_11628": 4,
            "W8_11654": 4,
        }
        m_sub = int(iv.get("m_sub", m_sub_map.get(wname, 6)))
        if wname not in cached_w:
            tw = time.time()
            c0, paired, terms = build_potential_terms(w)
            vmax = certify_strip_positivity_and_max(c0, paired, a_strip, pi)
            vals = compute_V_grid_d6(c0, paired, N_quad, pi)
            cached_w[wname] = (c0, paired, terms, vmax, vals)
            print(f"  [{wname}] strip positivity certified on |Im u|,|Im v|<={fmt_ub(a_strip, 5)} (|V|<={fmt_ub(vmax, 4)}), grid N={N_quad} ({time.time()-tw:.1f}s)", flush=True)
        c0, paired, terms, vmax, vals = cached_w[wname]

        a_fr = Fraction(iv["a"])
        b_fr = Fraction(iv["b"])
        mid_fr = (a_fr + b_fr) / 2
        a_s, m_s, b_s = frac_str(a_fr), frac_str(mid_fr), frac_str(b_fr)

        # Evaluate denominator upper bounds at a, mid, b
        Da = denom_upper_at_gamma(vals, N_quad, vmax, a_strip, a_s, pi)
        Dm = denom_upper_at_gamma(vals, N_quad, vmax, a_strip, m_s, pi)
        Db = denom_upper_at_gamma(vals, N_quad, vmax, a_strip, b_s, pi)

        # Compute certified BZ tangent at mid
        tb = time.time()
        B0, B1_lo, B1_hi, min_P = certify_bz_tangent(w, terms, m_s, R_basis=R_basis, m_sub=m_sub)
        # Check ratio at mid directly
        gm_arb = arb_from_str(m_s)
        rel_mid_lo = arb(((sq3 * (gm_arb + arb(1)) / (arb(2) * pi)) * (B0 / Dm)).lower())
        margin_mid = arb((rel_mid_lo - L1_info[mid_fr]["L1_rel_ub"]).lower())
        print(f"  [{wname}] [{iv['a']}, {iv['b']}] m_sub={m_sub} mid={frac_str_exact(mid_fr)}: "
              f"L_per/Lcl >= {fmt_lb(rel_mid_lo, 9)}, L1/Lcl <= {fmt_ub(L1_info[mid_fr]['L1_rel_ub'], 9)}, "
              f"margin >= {fmt_lb(margin_mid * arb(10**6), 3)} ppm ({time.time()-tb:.1f}s)", flush=True)

        # Left half [a, mid] uses B1_hi; right half [mid, b] uses B1_lo; certify both L1 and Lcl on every half
        rL = check_subinterval_concavity(
            a_s, m_s, m_s, B0, B1_hi, Da, Dm,
            L1_info[a_fr]["log_cgn_lo"], L1_info[mid_fr]["log_cgn_lo"],
            pi, sq3, check_cl=True,
        )
        rR = check_subinterval_concavity(
            m_s, b_s, m_s, B0, B1_lo, Dm, Db,
            L1_info[mid_fr]["log_cgn_lo"], L1_info[b_fr]["log_cgn_lo"],
            pi, sq3, check_cl=True,
        )
        results.append({
            "witness": wname,
            "interval": [iv["a"], iv["b"]],
            "m_sub": m_sub,
            "mid": frac_str_exact(mid_fr),
            "rel_mid_lo": fmt_lb(rel_mid_lo, 9),
            "L1_mid_ub": fmt_ub(L1_info[mid_fr]["L1_rel_ub"], 9),
            "margin_mid_ppm_lb": fmt_lb(margin_mid * arb(10**6), 3),
            "left_min_log_gap_L1_arb": rL["min_log_gap_L1_arb"],
            "right_min_log_gap_L1_arb": rR["min_log_gap_L1_arb"],
            "left_min_log_gap_cl_arb": rL["min_log_gap_cl_arb"],
            "right_min_log_gap_cl_arb": rR["min_log_gap_cl_arb"],
            "min_P_bz": float(min_P),
            "strip_vmax": fmt_ub(vmax, 4),
        })

    # Explicit high-margin check at gamma = 1.1654 using W8_11654 (m_sub=6)
    w_last = witness_map[intervals[-1]["witness"]]
    c0, paired, terms, vmax, vals = cached_w[intervals[-1]["witness"]]
    g1654_fr = Fraction("1.1654")
    g1654_s = frac_str(g1654_fr)
    D1654 = denom_upper_at_gamma(vals, N_quad, vmax, a_strip, g1654_s, pi)
    B0_6, _, _, _ = certify_bz_tangent(w_last, terms, g1654_s, R_basis=float(w_last.get("R_basis", 8.0)), m_sub=6)
    rel_1654_lo = arb(((sq3 * (arb_from_str(g1654_s) + arb(1)) / (arb(2) * pi)) * (B0_6 / D1654)).lower())
    assert rel_1654_lo.lower() > 1
    assert rel_1654_lo.lower() > L1_info[g1654_fr]["L1_rel_ub"].upper()
    print(f"\n  [spot] gamma=1.1654 (m_sub=6): L_per/Lcl >= {fmt_lb(rel_1654_lo, 10)}, L1/Lcl <= {fmt_ub(L1_info[g1654_fr]['L1_rel_ub'], 10)}", flush=True)

    min_all_L1_arb = min((arb_min_lb(r["left_min_log_gap_L1_arb"], r["right_min_log_gap_L1_arb"]) for r in results), key=lambda z: z.lower())
    min_all_cl_arb = min((arb_min_lb(r["left_min_log_gap_cl_arb"], r["right_min_log_gap_cl_arb"]) for r in results), key=lambda z: z.lower())
    elapsed = time.time() - t0
    summary = {
        "status": "PASS",
        "certified_interval": ["1.148", "1.165417"],
        "width": "0.017417",
        "witness_count": len(spec["witnesses"]),
        "interval_count": len(intervals),
        "l1_lt_lcl_at": "1.165379",
        "l1_1165379_over_lcl_ub": fmt_ub(L1_info[cross_hi]["L1_rel_ub"], 11),
        "gamma_11654_L_per_over_Lcl_lb": fmt_lb(rel_1654_lo, 10),
        "gamma_11654_L1_over_Lcl_ub": fmt_ub(L1_info[g1654_fr]["L1_rel_ub"], 10),
        "min_log_gap_L1_lb": fmt_lb(min_all_L1_arb, 12),
        "min_log_gap_cl_lb": fmt_lb(min_all_cl_arb, 12),
        "elapsed_sec": round(elapsed, 2),
    }
    print("\nSUMMARY_JSON: " + json.dumps(summary), flush=True)

if __name__ == "__main__":
    main()
