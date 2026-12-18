"""Independent exact check using an upper hull and Bernstein coefficients."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path

Q = F("0.250875385")


def check_convention():
    # Equality on the Boolean cube proves equality of these multilinear forms.
    for a,b,c,d,e,f in product((0, 1), repeat=6):
        target = -2*a-b-d + a*(d+e+f) + b*(d+e-f) + c*(d-e)
        A1,A2,A3,B1,B2,B3 = e,d,f,b,a,c
        x,y = A1+A2-1, A2-A1
        u,v = B1+B2-1, B2-B1
        twice = 2*x*u+x-u-2 + y*(2*B3-1) + (2*A3-1)*v
        if twice != 2*target:
            raise ValueError("convention mismatch")


def verify(points, q):
    # Discard points on or below a chord. At any slope, one of the chord's
    # endpoints does at least as well as the discarded point.
    hull = []
    for x,g in points:
        if g <= 0:
            raise ValueError("storage must be positive")
        while len(hull) >= 2:
            a,b = hull[-2]
            c,d = hull[-1]
            if (d-b)*(x-c) > (g-d)*(c-a):
                break
            hull.pop()
        hull.append((x,g))

    prev = None
    j = 0
    for x,g in points:
        def required(u, value):
            return q+1-x*u-(x-u)/2-value
        while j+1<len(hull) and required(*hull[j+1]) <= required(*hull[j]):
            j += 1
        k = required(*hull[j])
        end = 4*g*k+x*x-1
        if end < 0:
            raise ValueError(f"endpoint failed at {x}")
        if prev:
            # On a segment write 4*g*k + x² - 1 in the Bernstein basis.
            # Nonnegative iff M >= -sqrt(start*end) for nonnegative endpoints.
            a,b,c,start = prev
            mid = 2*(b*k+c*g) + a*x - 1
            if mid < 0 and mid**2 > start*end:
                raise ValueError(f"interior failed between {a} and {x}")
        prev = x,g,k,end


if __name__ == '__main__':
    check_convention()
    entries = Path(__file__).with_name('knots.txt').read_text().splitlines()
    if len(entries) != 100001:
        raise ValueError("unexpected grid size")
    data = [(F(i,50000)-1, F(int(s),10**15)) for i,s in enumerate(entries)]
    verify(data,Q)
    print("Independent exact check passed for all intervals and score coefficients.")
