"""Exact rational ground-energy brackets for small real symmetric matrices.
Positive-definite LDL pivots prove strict lower bounds; failure means only
not positive definite. Rayleigh quotient supplies upper bound. No uniqueness
claim; rational input only (no implicit approximation of floating data).
"""
from fractions import Fraction as F
import unittest

def rational(x):
    if isinstance(x,(int,F)) and not isinstance(x,bool): return F(x)
    raise ValueError('exact int or Fraction required')

def bracket(matrix,vector=None,steps=24):
    n=len(matrix)
    if not 1<=n<=32 or not isinstance(steps,int) or not 0<=steps<=64 or any(len(row)!=n for row in matrix): raise ValueError('invalid dimensions or budget')
    A=[[rational(x) for x in row] for row in matrix]
    if any(A[i][j]!=A[j][i] for i in range(n) for j in range(i)): raise ValueError('not symmetric')
    low=min(A[i][i]-sum(abs(A[i][j]) for j in range(n) if i!=j) for i in range(n)); high=min(A[i][i] for i in range(n))
    if vector is not None:
        v=list(map(rational,vector))
        if len(v)!=n or not any(v): raise ValueError('invalid trial vector')
        high=min(high,sum(v[i]*A[i][j]*v[j] for i in range(n) for j in range(n))/sum(x*x for x in v))
    def pd(t):
        # exact symmetric Schur complement, positive pivots iff positive definite
        B=[row.copy() for row in A]
        for i in range(n): B[i][i]-=t
        for i in range(n):
            pivot=B[i][i]
            if pivot<=0: return False
            for j in range(i+1,n):
                for l in range(j,n):
                    B[j][l]-=B[i][j]*B[i][l]/pivot; B[l][j]=B[j][l]
        return True
    for _ in range(steps):
        if low==high: break
        mid=(low+high)/2
        if pd(mid): low=mid
        else: high=mid
    return low,high

class Tests(unittest.TestCase):
    def test_exact(self): self.assertEqual(bracket([[2,1],[1,2]],[1,-1]),(F(1),F(1)))
    def test_irrational(self):
        l,h=bracket([[0,1],[1,1]],steps=40); self.assertLess(h-l,F(1,10**11))
        self.assertGreaterEqual(l*l-l,1); self.assertLessEqual(h*h-h,1)
    def test_degenerate(self): self.assertEqual(bracket([[0,0],[0,0]]),(F(0),F(0)))
    def test_indefinite(self):
        l,h=bracket([[3,4],[4,-3]],steps=24); self.assertLessEqual(l,-5); self.assertGreaterEqual(h,-5)
    def test_invalid(self):
        for a in ([[1.,0],[0,2]],[[1,2],[0,1]],[]):
            with self.assertRaises(ValueError): bracket(a)
    def test_fraction(self): self.assertEqual(bracket([[F(1,3)]]),(F(1,3),F(1,3)))
