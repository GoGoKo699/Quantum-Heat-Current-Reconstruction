"""Exact obstruction for a fixed singleton with equal opposite contrasts.

Use Python 3 with SymPy. The required calculations use integer arithmetic.
Coordinate order is a,b,d with c=a. Edge order is 01,12,23,30,02,13.
"""
from itertools import permutations
from math import prod

from sympy import ZZ
from sympy.polys.rings import ring


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def reduce_ratio(numerator, denominator):
    common = numerator.gcd(denominator)
    return numerator.exquo(common), denominator.exquo(common)


def verify():
    ring3, a, b, d = ring('a,b,d', ZZ)
    c = a
    T = a*b*c + a*b*d + a*c*d + b*c*d
    # P = p/w. Scale all n_i and affine flow numerators by w.
    w = (2*a+b+d)*(a*a*(b+d)+2*a*b*d+2*a*d*d+2*b*d*d-b+d)
    p = -a*d*(b-d)*(a*a*(b+d)+2*a*b*d+2*a+b+d)
    n = [(p+w*a*d)*(a+d), (w*a*b-p)*(a+b),
         (p+w*b*c)*(b+c), (w*c*d-p)*(c+d)]
    j = [2*w*a*b*d+p*(b-d), 2*w*b*c*a+p*(a-c),
         2*w*c*b*d+p*(d-b), 2*w*d*c*a+p*(c-a), p, -p]
    g = [-b-d, -a-c, -b-d, -a-c, ring3.one, ring3.one]
    weight = [a*c*(a*a-1)*n[2]*n[3], b*d*(b*b-1)*n[3]*n[0],
              a*c*(c*c-1)*n[0]*n[1], b*d*(d*d-1)*n[1]*n[2],
              (T*T-(c*d-a*b)**2)*n[1]*n[3],
              (T*T-(a*d-b*c)**2)*n[0]*n[2]]
    J = 4*a*b*c*d*prod(n)

    def coeff(edges):
        return [sum(weight[i]*j[i]**(2-k)*g[i]**k for i in edges)
                for k in range(3)]

    A0, A1, A2 = coeff([0, 3, 4])
    B0, B1, B2 = coeff([1, 2, 5])
    check(A1*B2 == B1*A2, 'stationary parameter')
    # X/Y = 1 - A at the midpoint, Z/W = B at the midpoint.
    X, Y = reduce_ratio(J*A2-A0*A2+A1*A1, J*A2)
    Z, W = reduce_ratio(B0*B2-B1*B1, J*B2)
    F, den = reduce_ratio(4*Z*Y*Y-3*W*X*X, W*Y*Y)
    check(F.LC == 5, 'normalization of the trace numerator')

    # K is the positive squared-separation numerator after multiplication
    # by B2^2 g_1 g_2. Indices here start at zero.
    r = [j[i]*B2-g[i]*B1 for i in range(6)]
    K = -r[1]*r[2]-g[1]*r[2]*r[5]-g[2]*r[1]*r[5]
    factors = [f for f, power in K.factor_list()[1] if len(f) == 103]
    check(len(factors) == 1, 'separation factor')
    H = 64*factors[0]
    check(H.LC == 64, 'normalization of the separation factor')
    multiplier = K.exquo(H*n[0]*n[1]*n[2])
    for f in [w, den, multiplier]:
        shifted = f.compose([(t, t+1) for t in (a, b, d)])
        check(shifted and min(shifted.values()) > 0, 'positive factor')

    L = (16*b*d*(b+d)*(a+b)**2*(a+d)**2*(5*a*a+3*a*(b+d)+5*b*d-4)
         + 128*b*d*d*(a+b)*(a+d)**2*(d-b)*(a*a+a*b+b*b-1))
    # 256 F = H (L + m(d-b)^2) + (d-b)^2 (G - m H).
    G = (256*F-H*L).exquo((d-b)**2)
    for i, j0, k in permutations([a, b, d]):
        if (i, j0, k) == (a, b, d):
            m = 43*(b**3-a)*d**4
        elif (i, j0, k) == (a, d, b):
            m = 64*b**3*d**4
        else:
            m = ring3.zero
        # Substitute i=1+x, j0=i(1+y), k=j0(1+z).
        for f in [L+m*(d-b)**2, G-m*H]:
            # Map exponents first, then translate all variables by one.
            order = [(a, b, d).index(v) for v in (i, j0, k)]
            terms = {}
            for key, value in f.items():
                e, g0, h = [key[t] for t in order]
                terms[e+g0+h, g0+h, h] = value
            shifted = ring3.from_dict(terms).compose([(a, a+1), (b, b+1), (d, d+1)])
            check(min(shifted.values()) > 0, 'ordered coefficient test')


if __name__ == '__main__':
    verify()
    print('Fixed singleton, equal opposite contrasts: all six orders verified.')
