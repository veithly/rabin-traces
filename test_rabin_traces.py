import itertools
import unittest

from rabin_traces import normalize, make_trace, verify_trace


def trial(f, p):
    """Independent monic trial division via direct cancellation from the top."""
    d = len(f) - 1
    if d <= 0:
        return False
    for j in range(1, 1 + d // 2):
        for low in itertools.product(range(p), repeat=j):
            r = list(f)
            for i in reversed(range(j, d + 1)):
                for k, a in enumerate(low):
                    r[i - j + k] = (r[i - j + k] - r[i] * a) % p
            if not any(r[:j]):
                return False
    return True


class RabinTests(unittest.TestCase):
    def test_exhaustive(self):
        for p, top in [(2, 8), (3, 5), (5, 3)]:
            for d in range(1, top + 1):
                for low in itertools.product(range(p), repeat=d):
                    for lead in range(1, p):
                        f = low + (lead,)
                        t = make_trace(f, p)
                        self.assertEqual(t is not None, trial(f, p))
                        self.assertEqual(t is not None, verify_trace(f, p, t))

    def test_reduction(self):
        self.assertEqual(normalize((-1, 16, 9, 3), 3), (2, 1))
        self.assertEqual(make_trace((1, -1, 4), 2), make_trace((1, 1), 2))

    def test_multiplicity(self):
        self.assertIsNone(make_trace((1, 0, 1, 0, 1), 2))
        self.assertIsNone(make_trace((2, 0, 0, 1), 3))

    def test_constants_and_linear(self):
        for p in (2, 3, 5, 7):
            for c in range(p):
                self.assertIsNone(make_trace([c], p))
                self.assertTrue(verify_trace([c, -1], p, make_trace([c, -1], p)))

    def test_corruption(self):
        f = (1, 1, 0, 0, 1)
        res, inv = make_trace(f, 2)
        for bad in (None, 1, (), (res, {}), (res[:-1], inv), (res, {1: (), 2: ()}),
                    (((), *res[1:]), inv), ((res[0], (), *res[2:]), inv),
                    (res, {True: inv[1], 2: inv[2]}), (res, {1: inv[1] + (0,), 2: inv[2]})):
            self.assertFalse(verify_trace(f, 2, bad))

    def test_primitive_example(self):
        f = [1, 1, 0, 1, 1, 0, 0, 0, 1]
        self.assertTrue(verify_trace(f, 2, make_trace(f, 2)))

    def test_invalid_inputs(self):
        for p in (True, 0, 1, -3, 4, 9, 15, 25, 2.0):
            with self.assertRaises(ValueError):
                make_trace([1], p)
        with self.assertRaises(TypeError):
            make_trace([1, 0.2, 1], 3)


if __name__ == "__main__":
    unittest.main()
