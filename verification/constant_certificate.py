"""Exact sign certificate for the equal-exit four-state calculation.

Use Python 3 with SymPy and NumPy. All array entries are arbitrary-precision
integers. Failure of any required sign or division stops the verification.
"""
from math import comb, prod
import numpy as np
from sympy import ZZ
from sympy.polys.rings import ring


R, a, b, c, d, P, C = ring('a,b,c,d,P,C', ZZ)
S = a + b + c + d
T = a*b*c + a*b*d + a*c*d + b*c*d
N = (a + d)*(a + b)*(b + c)*(c + d)
den = [a*d, a*b, b*c, c*d]
# Stationary weights p_i = n_i / (2 S den_i).
n = [(P + a*d)*(a + d), (a*b - P)*(a + b),
     (P + b*c)*(b + c), (c*d - P)*(c + d)]
J = a*b*c*d*prod(n)


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def trace_polynomials():
    # Edges 01,12,23,30,02,13. The contrasts are k/h. The numerators
    # j + C*g give 4S times the symmetric flows after multiplication by
    # 1/(bd),1/(ac),1/(bd),1/(ac),T/(abcd),T/(abcd), respectively.
    j = [2*a*b*d + P*(b-d), 2*b*c*a + P*(a-c),
         2*c*b*d + P*(d-b), 2*d*c*a + P*(c-a), P, -P]
    g = [-b-d, -a-c, -b-d, -a-c, R.one, R.one]
    h = [a, b, c, d, T, T]
    k = [R.one, R.one, R.one, R.one, c*d-a*b, a*d-b*c]
    m = [v + C*r for v, r in zip(j, g)]

    # Each reciprocal product M_ij M_ji is weight[e]*m[e]^2/(4J).
    weight = [a*c*(a*a-1)*n[2]*n[3], b*d*(b*b-1)*n[3]*n[0],
              a*c*(c*c-1)*n[0]*n[1], b*d*(d*d-1)*n[1]*n[2],
              (T*T-k[4]**2)*n[1]*n[3], (T*T-k[5]**2)*n[0]*n[2]]
    # Fscaled = 6J (tr(M^2) - 4/3) = f2 C^2 + 2 f1 C + f0.
    f2 = 3*sum(r*f*f for r, f in zip(weight, g))
    f1 = 3*sum(r*f*t for r, f, t in zip(weight, g, j))
    f0 = 3*sum(r*t*t for r, t in zip(weight, j)) - 8*J

    # Each triangle includes two cycle edges and one chord. Add both
    # orientations. 'omitted' is the fourth vertex and sign orients the chord.
    triangles = R.zero
    for i, j0, l, omitted, sign in [(0, 1, 4, 3, -1), (1, 2, 5, 0, -1),
                                    (2, 3, 4, 1, 1), (3, 0, 5, 2, 1)]:
        z = ((h[i]*h[j0]+1)*T + sign*(h[i]+h[j0])*k[l])*n[omitted]
        triangles += z*m[i]*m[j0]*m[l]
    # tr(M^3)/3 = triangles/(4J). E is scaled by 36J.
    e = 9*triangles.diff(C) + 4*(f1 + C*f2)
    e2, e1, e0 = (e.coeff_wrt(C, i) for i in (2, 1, 0))
    check(e.degree(C) == 2 and e2 == 54*a*b*c*d*(a+c)*(b+d)*S*(T+S),
          'determinant derivative')
    divisor = 12*(a*b*c*d)**2*(P+a*d)*(a*b-P)*(P+b*c)*(c*d-P)
    D = (f2*f0 - f1*f1).exquo(divisor)
    H = 4*e2*e0 - e1**2
    return D, H


def reduce_in_P(D, H):
    factor = 16*S*(T+S)
    check(D.degree(P) == 2 and D.coeff_wrt(P, 2) == factor*N, 'quadratic')
    check(H.degree(P) == 4, 'quartic')
    rem, W = H, R.zero
    # At each step rem = N^steps H + W D, by construction.
    for power in (4, 3, 2):
        q = rem.coeff_wrt(P, power).exquo(factor)*P**(power-2)
        rem, W = rem*N - q*D, W*N - q
    linear = (2*rem).exquo(27*(a*b*c*d)**2*(T+S))
    check(linear.degree(P) == 1 and W.degree(P) == 2, 'remainder')
    return linear, W


def translate(f, i, j=None):
    """Replace variable i by i+j, or by i+1 when j is absent."""
    terms = {}
    for key, value in f.items():
        index = list(key)
        for exp in range(key[i]+1):
            index[i] = exp
            if j is not None:
                index[j] = key[j] + key[i] - exp
            new = tuple(index)
            terms[new] = terms.get(new, 0) + value*comb(key[i], exp)
    return R.from_dict({k: v for k, v in terms.items() if v})


def chamber(f):
    # a=1+A, b=1+B, c=a+G, d=b+L.
    return translate(translate(translate(translate(f, 2, 0), 3, 1), 0), 1)


def nonnegative(f, strict=False):
    shifted = chamber(f)
    check(all(v >= 0 for v in shifted.values()), 'coefficient sign')
    if strict:
        check(shifted.get((0,)*6, 0) > 0, 'constant term')


def project(f):
    """P=ab t/(1+t), clearing a positive power of 1+t."""
    r = f.degree(P)
    cleared = sum(f.coeff_wrt(P, i)*(a*b*P)**i*(1+P)**(r-i)
                  for i in range(r+1))
    f = chamber(cleared)
    check(f.degree(C) == 0, 'unexpected C dependence')
    shape = tuple(1+f.degree(v) for v in (a, b, c, d, P))
    result = np.zeros(shape, dtype=object)
    for key, value in f.items():
        result[key[:5]] = int(value)
    return result


def child(f, axis, lower):
    """Translate by one using Pascal addition. Reverse the coefficients
    before and after translation for z/(1+z) instead of z+1.
    """
    if f is None:
        return None
    tmp = f.swapaxes(axis, 0)
    if lower:
        tmp = tmp[::-1]
    tmp = tmp.copy(order='C')
    for i in range(len(tmp)-1, 0, -1):
        tmp[i-1:-1] += tmp[i:]
    if lower:
        tmp = tmp[::-1]
    return tmp.swapaxes(0, axis)


def cover(arrays, depth=0):
    if np.all(arrays[0] >= 0) or np.all(arrays[1] >= 0):
        return 1
    active = arrays[:2] + [None if f is None or np.all(f >= 0) else f
                           for f in arrays[2:]]
    if all(f is None for f in active[2:]):
        return 1
    check(depth < 26, 'unresolved sign cell')
    return 1 + sum(cover([child(f, depth % 5, lower) for f in active], depth+1)
                   for lower in (True, False))


def main():
    D, H = trace_polynomials()
    linear, W = reduce_in_P(D, H)
    U, V = (linear.coeff_wrt(P, i) for i in (0, 1))
    w0, w1, w2 = (W.coeff_wrt(P, i) for i in (0, 1, 2))
    for f in (U, -V, w0, -w1, w2):
        nonnegative(f)
    nonnegative(w0 + a*b*w1, strict=True)
    # Bare comparisons 02,23,30 with their reverse rates.
    z02 = (T+c*d-a*b)*n[2]*den[0] - (T-c*d+a*b)*n[0]*den[2]
    z23 = (c+1)*n[3]*den[2] - (c-1)*n[2]*den[3]
    z30 = (d+1)*n[0]*den[3] - (d-1)*n[3]*den[0]
    nodes = cover([project(f) for f in (linear, D, z02, z23, z30)])
    check(nodes == 471, 'subdivision count')
    print(f'Equal exits: exact sign certificate passed ({nodes} nodes).')


if __name__ == '__main__':
    main()
