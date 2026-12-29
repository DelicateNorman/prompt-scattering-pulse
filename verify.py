"""Exact pulse coefficients and full-circle ripple tests for Section 6."""
from fractions import Fraction as Q
import json
from pathlib import Path
from flint import fmpz_poly as Poly

x = Poly([0, 1])


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def reflect(f, n):
    return Poly([f[i] for i in range(n, -1, -1)])


def sign_test(f):
    n = f.degree()
    start = reflect(reflect(f(2*x-1), n)(x+1), n)
    queue = [(start, 0)]
    leaves = depth = 0
    while queue:
        u, j = queue.pop()
        need(u[0] > 0 and u[n] > 0, "ripple")
        if all(c >= 0 for c in u):
            leaves += 1
            depth = max(j, depth)
        else:
            need(j < 26, "inconclusive")
            queue.append((u(1+2*x), j+1))
            queue.append((reflect(reflect(u,n)(1+2*x),n), j+1))
    return leaves, depth


def verify(record):
    need(type(record) is list and len(record) == 4 and
         all(type(t) is int for t in record), "format")
    n, K, alpha, digit = record
    need(3 <= n <= 256 and 0 < alpha < 15 and 0 <= K <= 10, "range")
    k = Q(18,19)+Q(K,n*n)
    power = k*k*361/360
    need(Q(9,10) <= power < 1, "cell")
    a, b = k.numerator, k.denominator
    p = 15*n*x**n + alpha*((n-1)*x**(n-1)-x)
    d = reflect(p,n)
    # t/sqrt(power) by direct polynomial substitution
    num = b*(38*p*d+p*p+d*d)
    den = 19*(a+b)*d*d+2*b*p*d+19*(b-a)*p*p
    coeff = []
    for i in range(n+1):
        v = int(num[i])-sum(int(den[j])*coeff[i-j] for j in range(1,i+1) if den[j])
        coeff.append(Q(v,int(den[0])))
    energy = power*coeff[n]**2
    need(energy < Q(1,2), 'slot')
    need(digit < energy*10**12 < digit+1, 'digits')

    T = [Poly([1]), x]
    for j in range(2,n+1):
        T.append(2*x*T[-1]-T[-2])

    def dot(u,v):
        prod = u*reflect(v,n)
        return sum(prod[n+i]*T[abs(i)] for i in range(-n,n+1))

    H, G = dot(d,d), dot(p,d)
    L = dot(x*p.derivative(),p)-dot(x*d.derivative(),d)
    need(H == dot(p,p), 'inner')
    top = 19*a*b*(19*H+G)*L
    bottom = n*(b*b*(19*G+H)**2+361*a*a*(H*H-G*G))
    low = sign_test(10*top-9*bottom)
    high = sign_test(11*bottom-10*top)
    return low, high


if __name__ == '__main__':
    rows = json.loads(Path(__file__).with_name('cases.json').read_text())
    need([r[0] for r in rows] == [128, 160], "orders")
    for row in rows:
        print(row, "leaves and depths", *verify(row))
    for bad in [[128,5,8,491007187916], [64,5,8,497606405904],
                [128,0,8,490844667960], [128,5,1,0], [128,5,False,0],[128,5,8]]:
        try:
            verify(bad)
        except ValueError as e:
            print("Rejected",bad,str(e))
        else:
            raise ArithmeticError("bad input accepted")
