"""Outward-rounded fixed-point intervals. All endpoints are Python integers."""
from fractions import Fraction
from math import isqrt

SCALE = 10**20

def floor_ratio(a, b):
    return a // b

def ceil_ratio(a, b):
    return -((-a) // b)

class Interval:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = box(other)
        return Interval(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        b = box(other)
        products = [x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return Interval(min(products)//SCALE, ceil_ratio(max(products), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        assert b.lo > 0
        return self * Interval(SCALE*SCALE//b.hi, ceil_ratio(SCALE*SCALE,b.lo))

    def __rtruediv__(self, other):
        return box(other)/self

    def sqrt(self):
        assert self.lo >= 0
        top = isqrt(self.hi*SCALE)
        return Interval(isqrt(self.lo*SCALE), top + (top*top < self.hi*SCALE))

def box(a, b=None):
    if isinstance(a, Interval):
        assert b is None
        return a
    lo, hi = Fraction(a), Fraction(a if b is None else b)
    return Interval((lo.numerator*SCALE)//lo.denominator,
                    ceil_ratio(hi.numerator*SCALE, hi.denominator))
