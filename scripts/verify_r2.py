"""Exact R2 checks for the reflection and four-pair theorems."""
from itertools import combinations
from math import prod
from verify_r1 import core

def compositions(total, count):
    for cuts in combinations(range(1, total), count-1):
        bounds = (0,) + cuts + (total,)
        yield tuple(b-a for a, b in zip(bounds, bounds[1:]))

def can_collide(left, right):
    # The local factors agree throughout a fixed (m,S,T) box.
    def coefficients(runs):
        p, h, _ = core(tuple((2 if j%2 == 0 else 0, v) for j,v in enumerate(runs)))
        return p,h
    # Evaluation only rejects pairs; surviving pairs get coefficient comparison.
    def evaluate(runs, x):
        p, h = 1, 0
        for j, size in enumerate(runs):
            w = 0 if j%2 else 2
            p, h = ((x-w*(size-1))*p-size*w*w*h,
                    size*p+(x+w*(size+1))*h)
        return p, h
    p,h = evaluate(left, 3)
    q,g = evaluate(right, 3)
    lhs, rhs = 4*(p-q), p-q+h-g
    if (not rhs and lhs) or (rhs and (lhs%rhs or lhs//rhs <= 0)):
        return False
    p,h = coefficients(left)
    q,g = coefficients(right)
    dp = [a-b for a,b in zip(p,q)]
    lhs = [a+b for a,b in zip(dp+[0], [0]+dp)]
    rhs = [a+b-c for a,b,c in zip(dp, h+(0,), g+(0,))] + [0]
    assert len(rhs) == len(lhs)
    for a,b in zip(lhs,rhs):
        if b:
            k,rem = divmod(a,b)
            return rem == 0 and k > 0 and all(u == k*v for u,v in zip(lhs,rhs))
    return not any(lhs)

def search_box(m, S, T):
    # Compress moment and product keys into one integer by mixed radix.
    # The product uses a tuple component of its own.
    times = [(t,prod(t)) for t in compositions(T,m-1)]
    counts = pairs = 0
    buckets = {}
    for s in compositions(S,m):
        ns = [sum(s[i:]) for i in range(1,m)]
        sq = [v*v for v in ns]
        ps = prod(s)
        for t,pt in times:
            a = sum(map(int.__mul__, ns,t))
            b = sum(map(int.__mul__, sq,t))
            key = (a*(T*S*S+1)+b, ps*pt)
            runs = tuple(v for pair in zip(s,t) for v in pair)+(s[-1],)
            old = buckets.get(key)
            if old is None:
                buckets[key] = runs
            else:
                if isinstance(old,tuple):
                    old = [old]
                    buckets[key] = old
                for prev in old:
                    assert not can_collide(prev,runs), (prev,runs)
                pairs += len(old)
                old.append(runs)
            counts += 1
    return counts,pairs


def reflected(runs, k):
    """Return W, Q(-y) and the reflected core quotient in ascending order."""
    a, b = (2*runs[0]-1, 1), (1,)

    def step(p, scale, q):
        out = [0, 0] + list(p)
        for i,v in enumerate(p):
            out[i] -= v
        for i,v in enumerate(q):
            out[i] += scale*v
        return tuple(out)

    for t,s in zip(runs[1::2], runs[2::2]):
        b = step(b, -2*t, a)
        a = step(a, 2*s, b)
    def finish(sign):
        # 2 y A + sign*k*A + k*(y-sign)*B
        out = [0] + [2*v for v in a]
        for i,v in enumerate(a):
            out[i] += sign*k*v
        for i,v in enumerate(b):
            out[i] -= sign*k*v
            out[i+1] += k*v
        assert all(v%2 == 0 for v in out)
        return tuple(v//2 for v in out)
    return finish(-1), finish(1), a


def root_counts(poly):
    """Sturm counts in (-infinity,0) and (0,infinity), for square-free input."""
    from math import gcd
    seq = [poly, tuple(i*v for i,v in enumerate(poly) if i)]
    while len(seq[-1]) > 1:
        b = seq[-1]
        a = list(seq[-2])
        while len(a) >= len(b):
            shift = len(a)-len(b)
            scale = a[-1]*(1 if b[-1]>0 else -1)
            a = [v*abs(b[-1]) for v in a]
            for i,v in enumerate(b):
                a[i+shift] -= scale*v
            while a and not a[-1]:
                a.pop()
            if a:
                g = gcd(*a)
                a = [v//g for v in a]
        assert a, 'multiple root in sample'
        seq.append(tuple(-v for v in a))
    def changes(values):
        signs = [v>0 for v in values if v]
        return sum(u!=v for u,v in zip(signs,signs[1:]))
    minus = changes([p[-1]*(-1)**(len(p)-1) for p in seq])
    zero = changes([p[0] for p in seq])
    plus = changes([p[-1] for p in seq])
    return minus-zero, zero-plus


def check_interlacing(w, qr):
    """Euclidean continued fraction for Q/(W-Q), cancelling shared roots implicitly."""
    from math import gcd
    q = tuple(v*(-1)**i for i,v in enumerate(qr))
    a, b = list(q), [v-u for v,u in zip(w[:-1],q[:-1])]
    while b:
        assert len(a) == len(b)+1 and b[-1] > 0
        r = a[:]
        while len(r) >= len(b):
            scale = r[-1]
            shift = len(r)-len(b)
            r = [v*b[-1] for v in r]
            for i,v in enumerate(b):
                r[i+shift] -= scale*v
            while r and not r[-1]:
                r.pop()
            if r:
                g = gcd(*r)
                r = [v//g for v in r]
        a,b = b,[-v for v in r]


def root_checks():
    import random
    from math import comb
    from verify_r1 import root_product
    rng = random.Random(157)
    for m in range(2,7):
        for _ in range(200):
            runs = tuple(rng.randint(1,12) for _ in range(2*m-1))
            k = rng.randint(1,9)
            w,qr,a = reflected(runs,k)
            assert root_counts(w) == (m,m)
            check_interlacing(w,qr)
            S,T = sum(runs[::2]),sum(runs[1::2])
            N,c = S+T,2*S-1
            neighbors = [sum(runs[j+1::2]) for j in range(1,len(runs),2)]
            e = comb(S,2) + sum(t*v for t,v in zip(runs[1::2],neighbors))
            tri = comb(S,3) + sum(t*comb(v,2) for t,v in zip(runs[1::2],neighbors))
            p3 = -c**3+3*c*w[-3]-3*w[-4]
            assert w[-2] == c and p3 == -c-24*e-48*tri+3*k*(N-1-4*e)
            def at(p,y):
                out = 0
                for coeff in reversed(p):
                    out = out*y+coeff
                return out
            assert w[0] == -qr[0] != 0
            assert at(w,-1)*runs[0] == -(runs[0]-1)*at(qr,1)
            assert at(qr,1) == (2+k)*(-4)**(m-1)*prod(runs)
            assert ((2+k)*runs[-1]*runs[0]*at(qr,-1) ==
                    -(runs[0]-1)*((2-k)*runs[-1]+k)*at(qr,1))
            for y in (2,3):
                assert (at(w,y)*at(w,-y)-at(qr,y)*at(qr,-y) ==
                        k*(k+2)*y*y*(y*y-1)**(2*m-2))
            # Independently evaluate the ordinary row-sum quotient at y=2.
            p,h = 1,0
            for j,v in enumerate(runs):
                d = 0 if j%2 else 2
                p,h = (1-d*(v-1))*p-v*d*d*h, v*p+(1+d*(v+1))*h
            assert at(qr,-2) == (2-k)*p-k*h
    assert reflected((1,1,6),6)[0] == root_product([-17,-1,2,3])
    w,qr,_ = reflected((1,1,2),4)
    assert at(w,1) == at(qr,-1) == at(w,-1) == 0
    print('Sturm certificates: 200 samples per m=2..6; every W has m roots of each sign.')
    print('Interlacing, reflection identity, endpoint values, cubic Newton sum and mixed-sign witnesses: OK.')


def four_pair_checks():
    import sympy as sp
    from fractions import Fraction
    from verify_r1 import cubic, root_product, eccentric_polys, charpoly, adjacency
    y = sp.symbols('y')
    for runs,k,expected in [((1,)*7,1,22), ((2,1,2,1,3,1,5),2,Fraction(2196,23))]:
        w,_,_ = reflected(runs,k)
        c = w[-2]
        b = Fraction(w[-4],c)-w[-3]
        assert b == expected
        W = sp.Poly.from_list(w[::-1],y)
        assert not (W % sp.Poly(y*y+c*y-sp.Rational(b),y)).is_zero
    # Exercise the only algebraic sextic flip, independent of graph realization.
    c,b,u,v,r,d = sp.symbols('c b u v r d')
    q = y*y+c*y-b
    f = y**6+u*y**4+v*y*y+r*y+d
    P = sp.Poly(q*f,y)
    assert sp.expand(P.nth(5)-c*P.nth(6)-c*b) == 0
    assert sp.expand(q*f-q*f.subs(y,-y)-2*r*y*q) == 0
    for triple,roots in [((8,5,6),(-5,3,14)), ((6,12,2),(-5,3,8)),
                         ((5,14,6),(-8,3,14))]:
        assert cubic(*triple) == root_product(roots)
        s,t,u = triple
        for k in (1,7):
            word = '0'*s+'1'*t+'0'*u+'1'*k
            expected = root_product([2*v for v in roots]+[-2]*(s+u-2)+
                                    [0]*(t-1)+[k-1]+[-1]*(k-1))
            assert eccentric_polys(word)[1] == expected
            if k == 1:
                adj = adjacency(word)
                distances = [[0 if i==j else 2-v for j,v in enumerate(row)]
                             for i,row in enumerate(adj)]
                ecc = list(map(max,distances))
                matrix = [[v if v==max(ecc[i],ecc[j]) else 0 for j,v in enumerate(row)]
                          for i,row in enumerate(distances)]
                assert charpoly(matrix) == expected
    print('Four-pair quadratic tests, sextic flip and three integral triples: OK.')


if __name__ == '__main__':
    import runpy
    from pathlib import Path
    if not __debug__:
        raise SystemExit('Run without -O; assertions must be enabled.')
    runpy.run_path(str(Path(__file__).with_name('verify_r1.py')), run_name='__main__')
    root_checks()
    four_pair_checks()
    for box,expected in [((4,24,20),(302841,4823)), ((5,17,15),(662480,99276))]:
        result = search_box(*box)
        assert result == expected
        print(f'(m,S,T)={box}: {result[0]} cores; {result[1]} candidate pairs; no collision for any positive k.')
    print('All exact R2 checks passed.')
