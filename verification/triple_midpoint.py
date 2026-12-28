"""Check uniqueness of the embedded stationary parameter for a fixed singleton.

Python 3 with SymPy. All divisions and coefficient tests are exact.
Use edge order 01,12,23,30,02,13, with singleton 0.
"""
from sympy import ZZ
from sympy.polys.rings import ring


def verify():
    R, a, b, c, d, P = ring('a,b,c,d,P', ZZ)
    S = a + b + c + d
    T = a*b*c + a*b*d + a*c*d + b*c*d
    n = [(P+a*d)*(a+d), (a*b-P)*(a+b),
         (P+b*c)*(b+c), (c*d-P)*(c+d)]
    j = [2*a*b*d + P*(b-d), 2*b*c*a + P*(a-c),
         2*c*b*d + P*(d-b), 2*d*c*a + P*(c-a), P, -P]
    g = [-b-d, -a-c, -b-d, -a-c, R.one, R.one]
    # Each reciprocal embedded rate product is proportional to
    # weight[e]*(j[e]+C*g[e])**2 with the same positive denominator.
    weight = [a*c*(a*a-1)*n[2]*n[3], b*d*(b*b-1)*n[3]*n[0],
              a*c*(c*c-1)*n[0]*n[1], b*d*(d*d-1)*n[1]*n[2],
              (T*T-(c*d-a*b)**2)*n[1]*n[3],
              (T*T-(a*d-b*c)**2)*n[0]*n[2]]

    def coefficients(edges):
        return (sum(weight[i]*j[i]*g[i] for i in edges),
                sum(weight[i]*g[i]**2 for i in edges))

    A1, A2 = coefficients([0, 3, 4])
    B1, B2 = coefficients([1, 2, 5])
    factor = (P+a*d)*(a*b-P)*(P+b*c)*(c*d-P)*a*b*b*c*c*d*(a+d)*(T+S)
    quotient = (A1*B2-A2*B1).exquo(factor)
    if quotient.degree(P) != 1:
        raise ArithmeticError('expected a linear polynomial in P')
    slope = quotient.coeff_wrt(P, 1)
    shifted = slope.compose([(x, x+1) for x in (a, b, c, d)])
    if not shifted or min(shifted.values()) <= 0:
        raise ArithmeticError('the shifted slope needs positive coefficients')
    return len(shifted), min(shifted.values())


if __name__ == '__main__':
    count, least = verify()
    print(f'Linear in P. Shifted slope has {count} terms, least coefficient {least}.')
