"""Two standard CTLNs and their sharp strict-input radii. See README.md."""
from fractions import Fraction as F
from math import factorial
import json

D = range(9)
S = 10**104
I = [[int(i == j) for j in D] for i in D]
LEVELS = (232, 88, 400, 280, 124, 16, 196, 340, 196)
SIGNS = (1, -1, 1, 1, -1, -1, 1, 1, -1)
DATA = (
    (290, '40.3349746151489276382720206625008391862350',
     '0.0002312705970887800600166674902602940982'),
    (98, '40.2880126364482579210674223751236031031649',
     '0.0002512106047458110926334260956986452714'),
)


def check(test, *details):
    if not test:
        raise ArithmeticError(details)


def ceildiv(x, d):
    return -(-x // d)


def l1(row):
    return sum(map(abs, row))


def norm(a):
    return max(map(l1, a))


def product(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def determinant(matrix):
    a = [list(map(F, row)) for row in matrix]
    v = 1
    for i in range(len(a)):
        pivot = next((r for r in range(i, len(a)) if a[r][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            v = -v
        v *= a[i][i]
        for j in range(i+1, len(a)):
            q = a[j][i] / a[i][i]
            a[j] = [x-q*y for x, y in zip(a[j], a[i])]
    return v


def witness(m):
    # Row i lists missing inputs, with source j at bit j.
    masks = (160, 24, m, 128, 320, 130, 10, 272, 10)
    check(all(0 <= row < 512 and not (row >> i & 1)
              for i, row in enumerate(masks)) and any(masks))
    eps, delta = F(1, 4), F(1, 2)
    check(0 < eps < delta/(1+delta))
    w = [[0 if i == j else -3*(1+(masks[i] >> j & 1)) for j in D] for i in D]
    a = [[w[i][j]-4*I[i][j] for j in D] for i in D]  # 4A
    check(norm(a) <= 40 and min(LEVELS) > 0)
    check(all(sum(x*y for x, y in zip(row, LEVELS)) == -4*1729 for row in a))

    # Characteristic coefficients of 4A via Newton sums. All leading Hurwitz minors positive.
    powers, coeffs, traces = I, [1], [0]
    for k in range(1, 10):
        powers = product(powers, a)
        traces.append(sum(powers[i][i] for i in D))
        q = -sum(coeffs[k-j]*traces[j] for j in range(1, k+1))
        check(q % k == 0)
        coeffs.append(q // k)
    def coeff(i):
        return coeffs[i] if 0 <= i <= 9 else 0
    for k in range(1, 10):
        h = [[coeff(2*j-i+1) for j in range(k)] for i in range(k)]
        check(determinant(h) > 0, 'Hurwitz', m, k)
    b = [[x*1729*S//(4*LEVELS[i]) for x in row] for i, row in enumerate(w)]
    return a, (b, 9), coeffs


# Matrices stored as (integer center, upper bound on induced infinity norm
# of error), both in units of 1/S.
def compose(left, right):
    a, e = left
    b, f = right
    p = [[x//S for x in row] for row in product(a, b)]
    return p, 9+ceildiv(e*(norm(b)+f)+norm(a)*f, S)


def derivative(ball, a):
    b, e = ball
    return [[x//4 for x in row] for row in product(b, a)], 9+10*e


def upper(ball):
    return norm(ball[0])+ball[1]


def exponential(a, h):
    """Taylor series for exp(hA) on 0 <= h <= 1/8."""
    check(0 <= h <= F(1, 8))
    order = 110
    check(4*F(5, 4)**(order+1)*S < factorial(order+1))
    p = [[S*v for v in row] for row in I]
    e = 0
    for k in range(order, 0, -1):
        numerator, divisor = h.numerator, 4*k*h.denominator
        p = [[x*numerator//divisor + S*I[i][j] for j, x in enumerate(row)]
             for i, row in enumerate(product(p, a))]
        e = 9+ceildiv(e*40*numerator, divisor)
    return p, e+1


def signed(row):
    return sum(s*x for s, x in zip(SIGNS, row))


def local_peak(a, initial, time, radius):
    # The complete window |t-time| <= 1/128.
    E = exponential(a, time/512)
    for _ in range(9):
        E = compose(E, E)
    b = compose(initial, E)
    d = derivative(b, a)
    d2 = derivative(d, a)
    d3 = derivative(d2, a)
    check(all(s*x > b[1]+ceildiv(2*upper(d), 128)
              for s, x in zip(SIGNS, b[0][5])), 'input signs')
    other = max(l1(row) for i, row in enumerate(b[0]) if i != 5)
    check(other+b[1]+ceildiv(2*upper(d), 128) < 3000*S)
    check(signed(d2[0][5])+d2[1]+ceildiv(2*upper(d3), 128) < -500*S)
    slope = F(abs(signed(d[0][5]))+d[1], S)
    check(slope < F(1, 10**36), 'stationary point', slope)
    value = signed(b[0][5])
    lo = F(value-b[1], S)
    hi = F(value+b[1], S)+slope**2/1000
    check(lo > 3500)
    check(radius < 1/hi <= 1/lo < radius+F(1, 10**40), 'radius')
    return value-b[1]


def outside(a, initial, time, target):
    # Dyadic enclosures for exp(hA), h = 2^k. Reduce infinite time to
    # [0,4096] by strict contraction of the time-4096 map.
    step = {-22: exponential(a, F(1, 2**22))}
    for k in range(-21, 13):
        step[k] = compose(step[k-1], step[k-1])
    check(upper(step[12]) < S, 'tail contraction')
    start = time-F(1, 128)
    end = time+F(1, 128)

    def visit(t, k, b):
        h = F(2)**k
        if k <= -3:
            if start <= t and t+h <= end:
                return 1
            # exp(10h) < 4. First test the whole row norm, then the tangent
            # segment plus a uniform second-order remainder.
            if 4*upper(b) < target:
                return 1
            d = derivative(b, a)
            if upper(b)+4*h*upper(d) < target:
                return 1
            n = 2**(-k)
            tangent = max(sum(abs(n*x+y) for x, y in zip(row, v))
                          for row, v in zip(b[0], d[0]))
            line = max(n*upper(b), tangent+n*b[1]+d[1])
            if n*line+2*upper(derivative(d, a)) < n*n*target:
                return 1
        check(k > -22, 'unresolved', t, k)
        left = visit(t, k-1, b)
        return left+visit(t+h/2, k-1, compose(b, step[k-1]))

    return visit(F(0), 12, initial)


def main():
    radii = []
    polys = []
    for mask, t, r in DATA:
        time, radius = F(t), F(r)
        a, b, poly = witness(mask)
        polys.append(poly)
        target = local_peak(a, b, time, radius)
        leaves = outside(a, b, time, target)
        check(radius+F(1, 10**40) < F(min(LEVELS), 1729))
        radii.append(radius)
        print('mask', mask, 'pieces', leaves, 'radius lower endpoint', r, flush=True)
    check(polys[0] == polys[1])
    width = F(1, 10**40)
    x, y = radii
    check(F('8.62193807082898') < 100*(y/(x+width)-1))
    check(100*((y+width)/x-1) < F('8.62193807082899'))
    print(json.dumps({'interval': ['1', '1']}))


if __name__ == '__main__':
    main()
