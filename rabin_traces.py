"""Frobenius/Bézout proofs of polynomial irreducibility over prime fields.

A coefficient sequence starts at degree zero. Empty tuples represent zero.
No external packages; for moderate-size inputs, not cryptographic use.
"""
from math import isqrt

__all__ = ["make_trace", "verify_trace", "normalize"]


def _prime(p):
    if type(p) is not int or p < 2 or any(p % i == 0 for i in range(2, isqrt(p) + 1)):
        raise ValueError("p must be prime")


def _norm(f, p):
    f = list(f)
    if any(type(a) is not int for a in f):
        raise TypeError("integer coefficients required")
    a = [c % p for c in f]
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def normalize(coeffs, p):
    """Reduce coefficients modulo p and drop trailing zeros."""
    _prime(p)
    return _norm(coeffs, p)


def _diff(x, y, p):
    v = [0] * max(len(x), len(y))
    for i, a in enumerate(x):
        v[i] = a
    for i, b in enumerate(y):
        v[i] -= b
    return _norm(v, p)


def _mul(x, y, p):
    if not x or not y:
        return ()
    z = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i + j] += a * b
    return _norm(z, p)


def _divide(x, y, p):
    if not y:
        raise ZeroDivisionError()
    r = list(x)
    q = [0] * max(0, len(x) - len(y) + 1)
    inv = pow(y[-1], -1, p)
    for i in reversed(range(len(q))):
        q[i] = t = (r[i + len(y) - 1] * inv) % p
        for j, b in enumerate(y):
            r[i + j] -= t * b
    return tuple(q), _norm(r, p)


def _inverse(x, f, p):
    a, b = (), (1,)
    u, v = f, x
    while v:
        q, r = _divide(u, v, p)
        u, v = v, r
        a, b = b, _diff(a, _mul(q, b, p), p)
    return _mul(a, (pow(u[0], -1, p),), p) if len(u) == 1 else None


def _modpow(x, m, f, p):
    y = (1,)
    while m:
        if m % 2:
            y = _divide(_mul(y, x, p), f, p)[1]
        x = _divide(_mul(x, x, p), f, p)[1]
        m //= 2
    return y


def make_trace(coeffs, p):
    """Return residues and inverse witnesses, or None if not irreducible."""
    f = normalize(coeffs, p)
    d = len(f) - 1
    if d <= 0:
        return None
    x = _divide((0, 1), f, p)[1]
    residues = [x]
    inverses = {}
    for i in range(1, d + 1):
        y = _modpow(residues[-1], p, f, p)
        residues.append(y)
        if i < d and d % i == 0:
            a = _inverse(_diff(y, x, p), f, p)
            if a is None:
                return None
            inverses[i] = a
    if residues[-1] != x:
        return None
    return tuple(residues), inverses


def verify_trace(coeffs, p, trace):
    """Validate a trace without using extended Euclid or searching for roots.

    Malformed trace data returns False. A malformed problem raises.
    """
    f = normalize(coeffs, p)
    d = len(f) - 1
    if d < 1 or type(trace) is not tuple or len(trace) != 2:
        return False
    res, inv = trace
    if type(res) is not tuple or len(res) != d + 1 or type(inv) is not dict:
        return False
    if any(type(k) is not int for k in inv) or set(inv) != {i for i in range(1, d) if not d % i}:
        return False
    for t in (*res, *inv.values()):
        if type(t) is not tuple or len(t) > d or any(type(b) is not int for b in t):
            return False
        if _norm(t, p) != t:
            return False
    x = _divide((0, 1), f, p)[1]
    if res[0] != x or res[-1] != x:
        return False
    for i in range(1, d + 1):
        if res[i] != _modpow(res[i - 1], p, f, p):
            return False
        if i in inv:
            delta = _diff(res[i], x, p)
            if _divide(_mul(inv[i], delta, p), f, p)[1] != (1,):
                return False
    return True
