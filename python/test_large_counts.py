"""Checks the Python solvers on counts too large for floating point or 64-bit integers.

The cyclic group C_n acting on n positions with fixed color counts c_1, ..., c_k has a
closed-form count (necklaces with fixed content):

    (1/n) * sum over d dividing gcd(n, c_1, ..., c_k) of phi(d) * (n/d)! / ((c_1/d)! ... (c_k/d)!)

The tests compare the solvers with this formula, and check that a list of operations that
is not a group raises an error instead of returning a truncated count.

Run from this folder with: python -m unittest test_large_counts
"""
import unittest as ut
import importlib.util
from math import factorial, gcd
from functools import reduce
from os import path

import polya
import polyaburnside

_spec = importlib.util.spec_from_file_location(
    "polya_gen", path.join(path.dirname(path.abspath(__file__)), "polya-gen.py"))
polya_gen = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(polya_gen)

def _phi(n):
    """Euler's totient function."""
    return sum(1 for i in range(1, n+1) if gcd(i, n) == 1)

def _multinomial(parts):
    """The multinomial coefficient (sum of parts)! / prod(part!)."""
    return reduce(lambda a, b: a // factorial(b), parts, factorial(sum(parts)))

def necklaces(concentrations):
    """Exact number of necklaces with the given color counts under the cyclic group."""
    n = sum(concentrations)
    g = reduce(gcd, concentrations, n)
    total = sum(_phi(d)*_multinomial([c // d for c in concentrations])
                for d in range(1, g+1) if g % d == 0)
    assert total % n == 0
    return total // n

def cyclic_group(n):
    """All n rotations of n positions, zero-based."""
    return [[(i + r) % n for i in range(n)] for r in range(n)]

class TestLargeCounts(ut.TestCase):
    cases = [[32, 32], [40, 40], [20, 20, 20]]

    def test_above_float_precision(self):
        """The counts are far above 2^53 and, for the last two cases, above 2^63."""
        for concs in self.cases:
            n = sum(concs)
            exact = necklaces(concs)
            self.assertGreater(exact, 10**16)
            self.assertEqual(polya.polya(concs, cyclic_group(n)), exact)
            self.assertEqual(polya_gen.polya(concs, cyclic_group(n)), exact)
            #polyaburnside takes pairs of (site permutation, arrow permutation).
            agroup = [[op, [0]] for op in cyclic_group(n)]
            self.assertEqual(polyaburnside.polya(concs, agroup), exact)

    def test_known_values(self):
        """Values checked independently: C64 [32,32] and C80 [40,40]."""
        self.assertEqual(necklaces([32, 32]), 28634752211620266)
        self.assertEqual(necklaces([40, 40]), 1343840109168425292660)

    def test_not_a_group(self):
        """Rotations of 8 positions without the identity are not a group. The Burnside
        sum is 10*8 - 70 = 10, which 7 does not divide."""
        ops = cyclic_group(8)[1:]
        with self.assertRaises(ValueError):
            polya.polya([4, 4], ops)
        with self.assertRaises(ValueError):
            polya_gen.polya([4, 4], ops)
        with self.assertRaises(ValueError):
            polyaburnside.polya([4, 4], [[op, [0]] for op in ops])

if __name__ == '__main__':
    ut.main()
