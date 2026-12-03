"""Exact checks for the four-pair endpoint and moment tests."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import random
from contextlib import redirect_stdout
from io import StringIO
import subprocess
import sys

from verify_r2 import reflected


def evaluate(p, y):
    v = 0
    for a in reversed(p):
        v = v*y+a
    return v


def derivative(p):
    return tuple(i*p[i] for i in range(1, len(p)))


def moments(p, count):
    """Newton sums of a monic polynomial, coefficients in ascending order."""
    a = p[::-1]
    sums = [0]
    for j in range(1, count+1):
        lower = sum(a[i]*sums[j-i] for i in range(1, min(j, len(a))))
        sums.append(-lower - (j*a[j] if j < len(a) else 0))
    return sums


def quadratic_remainder(p, c, b):
    linear = constant = 0
    for a in reversed(p):
        linear, constant = constant-c*linear, a+b*linear
    return constant, linear


def moment_filter(w, c, b):
    full, pair = moments(w, 6), moments((-b, c, 1), 6)
    x, y, z = (full[j]-pair[j] for j in (2, 4, 6))
    return (min(x, y, z) > 0 and x*x <= 6*y and y*y <= x*z
            and y <= x*x and z <= x*y)


def algebra_checks():
    import sympy as sp
    y, u, v, r, d = sp.symbols('y u v r d')
    poly = (d, r, v, 0, u, 0, 1)
    powers = moments(poly, 6)
    assert sp.expand(powers[2]+2*u) == 0
    assert sp.expand(powers[4]+u*powers[2]+4*v) == 0
    assert sp.expand(powers[6]+u*powers[4]+v*powers[2]+6*d) == 0
    even = y**6+u*y**4+v*y*y+d
    residual = evaluate(poly, y)
    assert sp.expand(even**2-residual*residual.subs(y, -y)-r*r*y*y) == 0

    a, e, h, c, ell, i, j = sp.symbols('a e h c ell i j', nonzero=True)
    Hprime = (1-h*h)/2+(1-h)**2/c
    F = 1/a-1
    Fprime = -1/a+(1-1/i)/(2*a*a)
    Lprime = -(1-(h*F)**2)/2-ell/(2*e*e*j)
    slope = h/i-h*(1-h)-(1-h)**2*a*(1-2*(a-1)/c)-ell*(a/e)**2/j
    assert sp.cancel(2*a*a*(h*Fprime+Hprime*F-Lprime)+slope) == 0
    # Direct endpoint derivatives, including a unit first cell and Q(1)=0.
    for runs in product((1, 2), repeat=7):
        a, i, _, _, _, j, d = runs
        for k in (1, 3, 4, 17):
            w, qr, _ = reflected(runs, k)
            q = tuple((-1)**n*x for n, x in enumerate(qr))
            wr = tuple((-1)**n*x for n, x in enumerate(w))
            denom = evaluate(q, -1)
            def slope_at_minus_one(p):
                return Fraction(evaluate(derivative(p), -1)*denom
                                - evaluate(p, -1)*evaluate(derivative(q), -1), denom**2)
            ell = Fraction(k, k+2)
            val = 1-ell*(2-Fraction(1, d))
            assert Fraction(evaluate(wr, -1), denom) == val
            assert Fraction(evaluate(w, -1), denom) == Fraction(1, a)-1
            assert slope_at_minus_one(w) == -Fraction(1, a)+(1-Fraction(1, i))/(2*a*a)
            assert slope_at_minus_one(wr) == -(1-val*val)/2-ell/(2*d*d*j)

    for runs, k, B, rem, ranks, band in [
        ((3, 3, 2, 2, 3, 3, 1), 2, 96, (-96075128, 21452552), (1, 7, 0, 6), True),
        ((1, 3, 1, 1, 1, 1, 1), 10, 128, (17749360, -1677424), (0, 8, 0, 7), False),
    ]:
        w, qr, _ = reflected(runs, k)
        c = w[-2]
        assert c*B == w[-4]-c*w[-3] and quadratic_remainder(w, c, B) == rem
        q = tuple((-1)**n*x for n, x in enumerate(qr))
        def intervals(p):
            return [ab for ab, mult in sp.Poly.from_list(p[::-1], y).intervals(
                eps=sp.Rational(1, 1000)) for _ in range(mult)]
        alpha, beta = intervals((-B, c, 1))
        def rank(roots, target):
            assert all(hi < target[0] or lo > target[1] for lo, hi in roots)
            return sum(1 for _, hi in roots if hi < target[0])
        roots = intervals(q)
        assert tuple(rank(s, t) for s in (intervals(w), roots)
                     for t in (alpha, beta)) == ranks
        magnitude = [(min(abs(lo), abs(hi)), max(abs(lo), abs(hi))) for lo, hi in roots]
        assert all(hi < beta[0] or lo > -alpha[0] or
                   beta[1] < lo <= hi < -alpha[1] for lo, hi in magnitude)
        assert any(beta[1] < lo <= hi < -alpha[1] for lo, hi in magnitude) == band
    w, _, _ = reflected((3, 13, 17, 13, 6, 17, 15), 49)
    assert w[-4]-81*w[-3] == 81*7205 and moment_filter(w, 81, 7205)
    assert quadratic_remainder(w, 81, 7205) == (-706975615094, -96952039314)
    # Exercise the unbounded-c derivative branch with an odd denominator.
    sizes = c_candidates(5, 8, Fraction(15, 16), Fraction(28, 30), 69)
    assert (len(sizes), min(sizes), max(sizes)) == (301, 69, 825)
    print('Even-moment reconstruction, endpoint slopes, rational root ranks and residue band: OK.')


def reconnaissance():
    rng = random.Random(901)
    positive = integral = divisible = feasible = 0
    for i in range(40000):
        limit = (3, 12, 200, 10000)[i % 4]
        runs = tuple(rng.randint(1, limit) for _ in range(7))
        k = rng.choice((1, 2, 3, 4, 10, 100, limit**2))
        s = runs[::2]
        c = 2*sum(s)-1
        n = (sum(s[1:]), sum(s[2:]), s[3])
        numerator = k*(sum(s)-1)*c + sum(
            t*(8*v*v+k*(4*v-1)) for t, v in zip(runs[1::2], n))
        positive += numerator > 0
        b, rem = divmod(numerator, c)
        if rem:
            continue
        integral += 1
        w, _, _ = reflected(runs, k)
        assert c*b == w[-4]-c*w[-3]
        divisible += quadratic_remainder(w, c, b) == (0, 0)
        feasible += moment_filter(w, c, b)
    assert (positive, integral, divisible, feasible) == (40000, 902, 0, 0)
    print(f'40000 draws: {positive} positive B; {integral} integral; '
          f'{divisible} quadratic divisors; {feasible} pass the even-moment bounds.')


def derivative_pairs(a, e, h, ell, c):
    # 1/i = D + L/j. Here i is the first independent length on one
    # side and j the last independent length on the opposite side.
    delta = 1-h
    D = delta + delta**2*a*(c-2*a+2)/(c*h)
    L = ell*a*a/(h*e*e)
    # Cross-multiply once so that the loop uses only integers.
    dn, dd = D.as_integer_ratio()
    ln, ld = L.as_integer_ratio()
    for i in range(1, (dd-1)//dn+1):
        j, rem = divmod(ln*i*dd, ld*(dd-dn*i))
        if rem == 0:
            yield i, j


def possible_cores(S, a, d, i, j, budget, k):
    def cost(n):
        return 8*n*n+k*(4*n-1)
    rest = budget-i*cost(S-a)-j*cost(d)
    for n in range(d+1, S-a):
        middle, rem = divmod(rest, cost(n))
        if middle > 0 and rem == 0:
            yield (a, i, S-a-n, middle, n-d, j, d)


def compare_completions(S, a, b, d, e, k, budget, left, right):
    count = 0
    for i, jp in left:
        for ip, j in right:
            for core in possible_cores(S, a, d, i, j, budget, k):
                for mate in possible_cores(S, b, e, ip, jp, budget, k):
                    # Full shifted quotients suffice once local factors agree.
                    if sum(core) == sum(mate):
                        assert reflected(core, k)[1] != reflected(mate, k)[1]
                    count += 1
    return count


def endpoint_search(limit):
    """All S up to limit, with no bound on independent or universal lengths."""
    endpoints = first = both = completed = 0
    # a < b are the two first clique sizes; d > e are their last sizes.
    for a in range(2, limit-2):
        for b in range(a+1, limit-2):
            for e in range(a+1, limit-b-1):
                for d in range(max(e, b)+1, limit-a-1):
                    # M = (1/e - 1/d)/(1/a - 1/b); h = ell*M.
                    num, den = a*b*(d-e), d*e*(b-a)
                    top = 2*den*e*a
                    bottom = den*a*(e-1)-num*e*(a-1)
                    if bottom <= 0 or top % bottom:
                        continue
                    k = top//bottom
                    ell = Fraction(k, k+2)
                    h = ell*Fraction(num, den)
                    if not 0 < h < 1:
                        continue
                    slope = (1+h)/(1-h)
                    for S in range(max(a+d, b+e)+2, limit+1):
                        c = 2*S-1
                        if c % slope.denominator:
                            continue
                        B = 1+c*slope.numerator//slope.denominator
                        def minimum(first_size, last_size):
                            ns = (S-first_size, last_size+1, last_size)
                            return sum(8*n*n+k*(4*n-1) for n in ns)
                        budget = c*(B-k*(S-1))
                        if budget < max(minimum(a, d), minimum(b, e)):
                            continue
                        endpoints += 1
                        candidates = list(derivative_pairs(a, e, h, ell, c))
                        if candidates:
                            first += 1
                            partners = list(derivative_pairs(b, d, h, ell, c))
                            both += len(candidates)*len(partners)
                            completed += compare_completions(
                                S, a, b, d, e, k, budget, candidates, partners)
    return endpoints, first, both, completed


def c_candidates(a, e, h, ell, c_min):
    """Finite superset of odd c satisfying the derivative and first-cell cost."""
    delta = 1-h
    D = delta+delta**2*a/h
    C = 2*delta**2*a*(a-1)/h
    L = ell*a*a/(h*e*e)
    sizes = set()
    for i in range(1, (delta.denominator-1)//delta.numerator+1):
        gap = Fraction(1, i)-D
        if gap+C/c_min <= 0:
            continue
        if gap == 0:
            # j = (L/C)c, and c is odd.
            if (L/C).denominator % 2 == 0:
                continue
            k = 2*ell/(1-ell)
            A = 2*a-1
            sigma = (1+h)/delta
            lead = 2*i-sigma+k/2
            linear = i*(2*k-4*A)-1-k/2
            const = i*(2*A*A-k*(2*A+1))
            assert lead == (k+2)/2 - 2*(k+2)/(4+k/e) > 0
            bound = 1+(abs(linear)+abs(const))//lead
            sizes.update(range(c_min, int(bound)+1, 2))
            continue
        if gap < 0:
            upper = -C/gap
            sizes.update(range(c_min, (upper.numerator-1)//upper.denominator+1, 2))
        else:
            lower = L/(gap+C/c_min)
            upper = L/gap
            for j in range(max(1, -(-lower.numerator//lower.denominator)),
                           (upper.numerator-1)//upper.denominator+1):
                c = C/(L/j-gap)
                if c.denominator == 1 and c.numerator % 2:
                    sizes.add(c.numerator)
    return sizes


def long_core_search(max_k, min_S):
    # Called with min_S >= max_k+2. The stronger moment lower bound in
    # Section 4.5 bounds b. The two endpoint equations then determine d.
    assert min_S >= max_k+2
    tuples = checked = both = completed = 0
    for k in range(5, max_k+1):
        ell = Fraction(k, k+2)
        for b in range(3, 2+(k-2)*(k+3)//2):
            for a in range(2, b):
                upper_e = (k*a*(b-1)-1)//((k-2)*(b-a))
                for e in range(a+1, upper_e+1):
                    hn, hd = a*((k-2)*e-k), (k+2)*e*(a-1)
                    if not hd < 2*hn < 2*hd:
                        continue
                    # (k-2-k/d)/(k+2) = h*(1-1/b)
                    denom = (k-2)*hd*b-(k+2)*hn*(b-1)
                    if denom <= 0:
                        continue
                    d, rem = divmod(k*hd*b, denom)
                    if rem or d <= max(b, e):
                        continue
                    c_min = 2*max(min_S, a+d+2, b+e+2)-1
                    if any((hd-hn)**2*z*(c_min-2*z+2) >= hn**2*c_min
                           for z in (a, b)):
                        continue
                    h = Fraction(hn, hd)
                    if ((1+h)/(1-h)).denominator % 2 == 0:
                        continue
                    left = c_candidates(a, e, h, ell, c_min)
                    right = c_candidates(b, d, h, ell, c_min)
                    sizes = left & right
                    tuples += 1
                    for c in sizes:
                        B = 1+c*(1+h)/(1-h)
                        if B.denominator != 1:
                            continue
                        checked += 1
                        S = (c+1)//2
                        p = list(derivative_pairs(a, e, h, ell, c))
                        q = list(derivative_pairs(b, d, h, ell, c))
                        both += len(p)*len(q)
                        budget = c*(B.numerator-k*(S-1))
                        completed += compare_completions(S, a, b, d, e, k, budget, p, q)
    return tuples, checked, both, completed


def new_checks():
    algebra_checks()
    reconnaissance()
    small = endpoint_search(64)
    large = long_core_search(12, 65)
    assert small == (8533, 334, 53, 0)
    assert large == (255, 1, 0, 0)
    print(f'S <= 64, arbitrary k,T: endpoint records / first slope / paired lengths / completions = {small}.')
    print(f'5 <= k <= 12, S >= 65: endpoint records / integral-B sizes / paired lengths / completions = {large}.')
    print('All exact R3 checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O; assertions must be enabled.')
    baseline = Path(__file__).with_name('verify_r2.py')
    output = StringIO()
    with subprocess.Popen([sys.executable, '-B', str(baseline)]) as regression:
        with redirect_stdout(output):
            new_checks()
        if regression.wait():
            raise SystemExit('R1/R2 regression failed.')
    print(output.getvalue(), end='')

