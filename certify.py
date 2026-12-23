"""Rational interval certificate for the shared-count Gram construction.

Every interval is closed, with endpoints measured in 1/U units.
All inequalities affecting a verdict are integer or rational comparisons.
"""
from functools import lru_cache
from fractions import Fraction as Q
from math import comb, isqrt

U = 10**10 * (1 << 180)
ONE = (U, U)
ZERO = (0, 0)
PEEL = 4
RAW = 12
N = 56
END = 104
BAND = 7
LIMIT = U*4133428574//10**10


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def mul(x, y):
    corners = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1])
    return min(corners)//U, -(-max(corners)//U)


def divide(x, y):
    if y[0] <= 0:
        raise ArithmeticError
    return mul(x, (U*U//y[1], -(-U*U//y[0])))


def sqrt_iv(x):
    if x[0] < 0:
        raise ArithmeticError
    return isqrt(x[0]*U), isqrt(x[1]*U)+1


def powers(x, n):
    a = [ONE]
    for j in range(n):
        a.append(mul(a[-1], x))
    return a


@lru_cache(None)
def root(n, m, t):
    z = isqrt(comb(n, t)*comb(m, t)*U*U)
    return z, z+1


@lru_cache(1024)
def bare(endpoint):
    """Bounds on raw H for n>=12 at one exact rational q endpoint.

    After cancellation of q^(d/2), the denominator is a Bernstein
    polynomial with nonincreasing coefficients in the failure count.
    """
    q = Q(endpoint, U)
    x, y = q.numerator, q.denominator
    xp = [x**k for k in range(END+1)]
    yp = [(y-x)**k for k in range(END+1)]
    out = {}
    for n in range(RAW, END):
        weights = [xp[n-j]*yp[j] for j in range(n+1)]
        total = y**n
        for d in range(1, min(BAND, END-n)+1):
            den = sum(root(n, n+d, j)[0]*w for j, w in enumerate(weights))
            a = d*(d-1)//2
            num = U*U*total*xp[a]
            out[n, n+d] = (num//((den+sum(weights))*y**a),
                           num//(den*y**a)+1)
    return out


def early(q):
    """Interval propagation of the four triangular elimination steps."""
    stop = RAW-1+BAND
    qpow = powers(q, stop*stop//2)
    ppow = powers(sub(ONE, q), stop)
    c = [[ONE]*PEEL for n in range(stop+1)]
    projected = []

    def terms(n, m):
        return [mul(root(n, m, t), mul(ppow[t], qpow[n-t]))
                for t in range(n+1)]

    def bias(i, t):
        if i == 1 and t == 0:
            return ZERO
        return ONE

    # For rows 4,5,6 the first h's at steps 2,3 are fixed.
    prescribed = {
        (2, 4): (-98, 95), (2, 5): (-86, -52), (2, 6): (62, -71),
        (3, 4): (23, 98, 67), (3, 5): (45, 98, 1), (3, 6): (44, 80, -41)
    }

    def entry(n, m):
        d = m-n
        num = qpow[d*(d-1)//2]
        vals = terms(n, m)
        for i, u in enumerate(projected):
            for t in range(i+1):
                num = sub(num, mul(vals[t], mul(u[n][t], u[m][t])))
        den = ZERO
        for t, val in enumerate(vals):
            if t < PEEL:
                val = mul(val, mul(c[n][t], c[m][t]))
            if (n, m) in prescribed and t < n:
                num = sub(num, mul(val, fixed(n, m, t)))
                continue
            if n < PEEL:
                val = mul(val, bias(n, t))
            den = add(den, val)
        return divide(num, den)

    def fixed(n, m, t):
        z = prescribed[n, m][t]*U//100
        return z, z

    for i in range(PEEL):
        u = {}
        for m in range(i+1, stop+1):
            # For i=0 the scaled denominator equals one exactly.
            r = qpow[m*(m-1)//2] if i == 0 else entry(i, m)
            u[m] = []
            for t in range(i+1):
                h = mul(r, bias(i, t))
                if (i, m) in prescribed and t < i:
                    h = fixed(i, m, t)
                if (i, m) == (2, 3):
                    # Only the parameter set satisfying the obstruction is at issue.
                    if h[0] > U:
                        raise ArithmeticError
                    h = (h[0], min(U, h[1]))
                left = ZERO if (i, m) == (0, 1) else sqrt_iv(sub(ONE, mul(h, h)))
                u[m].append(mul(h, c[m][t]))
                c[m][t] = mul(left, c[m][t])
        projected.append(u)
    return {(n, n+d): entry(n, n+d)
            for n in range(PEEL, RAW) for d in range(1, BAND+1)}


def prefix(q):
    """Test the 101-by-101 band after subtracting the rowwise uncertainty."""
    H = early(q)
    lo, hi = bare(q[0]), bare(q[1])
    for key in lo:
        H[key] = (lo[key][0], hi[key][1])
    diagonal = [U*199//200]*(END+1)
    M = {}
    for (n, m), (x, y) in H.items():
        assert x <= y
        rad = (y-x+1)//2
        diagonal[n] -= rad
        diagonal[m] -= rad
        mid = (x+y)//2
        M[n, m] = mid, mid
    for i in range(PEEL, END+1):
        M[i, i] = diagonal[i], diagonal[i]
    # Interval Gaussian elimination on the single midpoint matrix.
    for i in range(PEEL, END+1):
        if M[i, i][0] <= 0:
            return False
        end = min(i+BAND, END)
        for j in range(i+1, end+1):
            r = divide(M[i, j], M[i, i])
            for k in range(j, end+1):
                M[j, k] = sub(M[j, k], mul(r, M[i, k]))
    return True


def cover(x, y, depth=0):
    try:
        if prefix((x, y)):
            return 1, depth
    except ArithmeticError:
        pass
    if depth >= 32:
        raise RuntimeError(('uncertified interval', Q(x, U), Q(y, U)))
    z = (x+y)//2
    a, d = cover(x, z, depth+1)
    b, e = cover(z, y, depth+1)
    return a+b, max(d, e)


def sqrt_lo(x):
    return Q(isqrt((x * U**2).__floor__()), U)


def sqrt_hi(x):
    return sqrt_lo(x)+Q(1, U)


def threshold():
    """Compare the two sides of the step-(2,3) obstruction.

    All bounds in lhs and rhs use only monotonicity of the separate
    nonnegative factors on each subinterval. Monotonicity of the
    difference above 0.413 is proved in the text.
    """
    def bounds(l, h):
        def poly(x):
            return 1+x+x*x
        def lhs(u, v):
            return 1-u**6-u**2*(1-v**2)*poly(u)
        def rhs(u, v, root):
            return (u**2*root((1-v*v)*(1-v**6))
                    + u*(1-v)*root((2-(1+v)**2)*(3-v**2*poly(v)**2))
                    + root(Q(3))*(1-v)**2)
        return lhs(h, l)-rhs(h, l, sqrt_hi), lhs(l, h)-rhs(l, h, sqrt_lo)

    for i in range(4130):
        assert bounds(Q(i, 10000), Q(i+1, 10000))[1] < 0
    a = Q(4133428573, 10**10)
    b = Q(LIMIT, U)
    assert bounds(a, a)[1] < 0 < bounds(b, b)[0]
    print("0.4133428573 < obstruction root < 0.4133428574.")


def check_upper():
    """Verify all four entries of each row of the table in upper.md."""
    points = [413720, 413740, 413900, 414214]
    bounds = [(385333, 595642, 18853, 147),
              (385631, 595589, 18474, 141),
              (386216, 595169, 15040, 94)]
    assert (1+Q(points[-1], 10**6))**2 > 2
    for i, row in enumerate(bounds):
        a, b = [Q(x, 10**6) for x in points[i:i+2]]
        f, g, h, j = [Q(x, 10**6) for x in row]
        w = b*b*(1-b*b)
        left = f-b**6-w*(1+b+b**2)
        assert left > 0 and left*left > w*w*(1+b*b+b**4)
        assert 4*g*g > 3*(1-a)**2*(2-a*(1+a)**2)**2
        d = 2*(1-a)*(2/(1+a)**2-1)
        M = 3*b*b*(1-a**3)-a**4*(1-b**3)**2/(1-a)
        assert h*h > d*M > 0
        assert 4*j*j > 3*b*b*d*d*(1-(1+a)**2/4)**2
        assert sum(row) < 10**6
        print(f"Four-level obstruction, table row {i+1}: sum {sum(row)}/10^6 < 1.")


def jacobi(q):
    """Lower bound on the minimum symbol of the Toeplitz Gram matrix."""
    z = Q(1)
    for i in range(1, 21):
        z *= (1-q**i)*(1-sqrt_hi(q**(2*i-1)))**2
    return z*(1-(q**21+2*sqrt_hi(q**41))/(1-q))


def fidelity(n, m, q):
    return sum(sqrt_lo(comb(n, t)*comb(m, t) * (1-q)**(2*t) * q**(n+m-2*t))
               for t in range(n+1))


def tail():
    q = Q(LIMIT, U)
    assert (1-q)**-3 < 6
    zeta = 2400*q**36
    assert zeta < Q(1, 10**10)
    r = (zeta+2*zeta**2)/(1-2*zeta**2)
    assert r < Q(1, 10**9)
    assert 2*zeta**2 < q   # the ratio to q increases as q**71
    distant = 2*(1-q)**(-11)*(q**28+2400*q**32)/(1-q**8)
    assert distant < Q(1, 10**6)
    perturbation = 2*BAND*r+distant
    assert perturbation < Q(2, 10**6)
    print("Entry replacement and band truncation together cost < 0.000002.")

    # For q <= 1/10 use only the off-diagonal row sum.
    p = Q(1, 10)
    rows = 2*(sqrt_hi((1+N*p)/(1+N)) + p/(1-p**2))
    assert rows < Q(19, 20)
    print("Tail from n=56 for q <= 1/10 has lower bound 0.05.")
    cuts = [p, Q(1, 5), Q(3, 10), Q(17, 50), q]
    for a, b in zip(cuts, cuts[1:]):
        z = jacobi(b)
        err = 2*sum(sqrt_hi(b**(d*d))*(1/fidelity(N, N+d, a)-1)
                    for d in range(1, BAND+1))
        err += 2*b**28/(1-b**8)
        margin = z-err
        assert margin > Q(1, 200)
        print(f"Tail {a} to {b}, lower bound {int(10**6*margin)}/10^6.")

    # pi^2 < 10, and only the uncorrected off-diagonals can see the transition.
    assert N+1-BAND >= RAW
    loc = Q(10, 4*(END-N)**2)*sum(
        d*d*q**(d*(d-1)//2) for d in range(1, BAND+1))
    assert loc < Q(37, 10000)
    assert Q(1, 200)-loc-perturbation > Q(13, 10000)
    # Compare exp(0.89) to the reciprocal of the lower root bound.
    x = Q(89, 100)
    z = Q(1)
    for k in range(8, 0, -1):
        z = 1+z*x/k
    print("Localization costs < 0.0037. Infinite Gram lower bound > 0.0013.")
    assert Q(4133428573, 10**10)*z > 1
    print("exp(-0.89) < 0.4133428573.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all exact checks execute.")
    threshold()
    leaves, depth = cover(0, LIMIT)
    print(f"q from 0 to 0.4133428574 covered by {leaves} boxes, max split depth {depth}.")
    print("For parameters passing the step-(2,3) obstruction, four eliminations valid.")
    print("Prefix n=4..104 of the band matrix >= I/200.")
    tail()
    check_upper()
