from decimal import Decimal, localcontext
from fractions import Fraction
import unittest

from buchstab_bounds import omega_bounds, term_bounds


class TestBuchstabBounds(unittest.TestCase):
    def test_invalid(self):
        for values in ((0,256,48),(256,0,48),(256,256,0)):
            with self.assertRaises(ValueError):
                term_bounds(values[0],panels=values[1],bits=values[2])
        with self.assertRaises(TypeError):
            term_bounds(512.0)

    def test_support_and_monotonicity(self):
        S,table=term_bounds(8*64,panels=64)
        self.assertEqual(table[0][64],(S,S))
        for k,row in enumerate(table,1):
            self.assertTrue(all(a<=b for a,b in row))
            self.assertTrue(all(a==b==0 for a,b in row[:k*64]))
            self.assertTrue(all(row[i][0]<=row[i+1][0] and row[i][1]<=row[i+1][1]
                                for i in range(len(row)-1)))
            if k>1: self.assertEqual(row[k*64],(0,0))

    def test_exact_integral_reference_for_second_term(self):
        S,table=term_bounds(8*256,panels=256)
        with localcontext() as c:
            c.prec=55
            for j in range(512,2049,13):
                truth=(Decimal(j)/256-1).ln()
                l,u=table[1][j]
                self.assertLessEqual(Decimal(l)/S,truth)
                self.assertLessEqual(truth,Decimal(u)/S)

    def test_base_omega(self):
        for j in (64,71,127,128):
            l,u=map(lambda p: Fraction(*p),omega_bounds(j,panels=64))
            self.assertEqual(l,Fraction(64,j))
            self.assertEqual(u,Fraction(64,j))

    def test_refinement_overlaps_and_narrows(self):
        a,A=term_bounds(8*128,panels=128)
        b,B=term_bounds(8*512,panels=512)
        for k in range(8):
            lo,hi=map(lambda x: Fraction(x,a),A[k][-1])
            l,u=map(lambda x: Fraction(x,b),B[k][-1])
            self.assertLessEqual(lo,u)
            self.assertLessEqual(l,hi)
            self.assertLessEqual(u-l,hi-lo)

    def test_one_panel_first_update(self):
        S,rows=term_bounds(3,panels=1,bits=10)
        self.assertEqual(rows[1][3],(S//2,S))
        self.assertEqual(rows[2][3],(0,0))


if __name__ == "__main__":
    unittest.main()
