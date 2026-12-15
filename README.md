# Rabin traces

Generate and check explicit irreducibility traces over a prime field with just
Python 3.8+ and its standard library. Not intended for large moduli, hostile
input, or constant-time cryptographic applications. The modulus is checked by
trial division.

```python
from rabin_traces import make_trace, verify_trace

f = (1, 1, 0, 0, 1)  # 1 + x + x**4
t = make_trace(f, 2)
assert t is not None and verify_trace(f, 2, t)
assert make_trace([1, 0, 1], 2) is None  # (1 + x)**2
```

Polynomials use integer coefficients, lowest degree first. Input is reduced
modulo the prime, including trimming trailing zeros. Traces are Python pairs:
a tuple of canonical residue tuples and a dictionary of inverse witnesses
indexed by the proper positive divisors of the degree. The zero polynomial and
constants are not irreducible. Nonmonic inputs are supported.

For degree d > 0, each step raises the previous residue to the p-th power
modulo f, starting from x mod f. Returning to x at step d means f divides
x^(p^d) - x. Each irreducible factor then has degree dividing d. At each
proper positive divisor j of d the difference of the j-th residue from the
initial residue must have an inverse modulo f, excluding factors of degree j.
The verifier checks every step and every supplied inverse by multiplication
and reduction, without recomputing Bézout coefficients.

Run `python -B -m unittest -v`. Tests include exhaustive comparison with
independent monic trial division in three fields, malformed traces and
repeated factors. MIT licensed.
