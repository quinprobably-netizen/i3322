"""Certify the Bellman inequality on a continuum with only integer arithmetic."""
from pathlib import Path

SCALE = 10**15
UPPER = 250_875_385_000_000  # units of 1/SCALE


def supports(g, n):
    """For x=i/n maximize g(u)+(x-1/2)u over u=j/n, scaled by 2 n² SCALE."""
    base = [2*n*n*y for y in g]
    out = [0]*len(g)
    def visit(first, last, left, right):
        if first > last:
            return
        mid = (first + last)//2
        slope = (2*(mid-n)-n)*SCALE
        def value(j):
            return base[j] + slope*(j-n)
        j = max(range(left, right+1), key=value)
        out[mid] = value(j)
        # A larger x raises larger j faster, so a maximizing j cannot decrease.
        visit(first, mid-1, left, j)
        visit(mid+1, last, j, right)
    visit(0, 2*n, 0, 2*n)
    return out


def failures(g, maximum, upper):
    n = len(g)//2
    for idx, support in enumerate(maximum):
        i = idx-n
        k = 2*n*n*(SCALE+upper) - i*n*SCALE - support
        y = g[idx]
        end = 2*y*k - (n*n-i*i)*SCALE**2
        if end < 0:
            yield i, 'endpoint'
        if idx:
            # Interpolate both factors between adjacent grid points. The
            # scaled product minus (1-x²)/4 is a*t² + b*t + start on [0,1].
            a = 2*(y-prev_y)*(k-prev_k) + SCALE**2
            b = end-start-a
            if a > 0 and -2*a < b < 0 and 4*a*start < b*b:
                yield i, 'interior'
        start, prev_y, prev_k = end, y, k


def load(path):
    g = [int(v) for v in path.read_text().splitlines()]
    if len(g)<3 or len(g)%2!=1 or min(g)<=0:
        raise ValueError("positive storage on an odd number of grid points required")
    return g


if __name__ == '__main__':
    g = load(Path(__file__).with_name('knots.txt'))
    maximum = supports(g, len(g)//2)
    error = next(failures(g, maximum, UPPER), None)
    if error:
        raise SystemExit(f"failed at grid index {error}")
    print(f"Verified {len(g)-1} intervals, upper bound {UPPER}/{SCALE}")
