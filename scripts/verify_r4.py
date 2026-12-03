"""Exact four-pair certificates. Run with python -B scripts/verify_r4.py."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import subprocess
import sys

from verify_r3 import (c_candidates, derivative_pairs, moments,
                       quadratic_remainder, reflected)


def first_cliques():
    """Enumerate the smaller first size after applying the analytic k bound."""
    counts = Counter()
    for a in (2, 3):
        for k in range(13, (4*a-2)*(a+1)):
            ell = Fraction(k, k+2)
            for b in range(a+1, 2+(k-2)*(k+3)//2):
                for e in range(a+1, 1+(k*a*(b-1)-1)//((k-2)*(b-a))):
                    den = k*a*(b-1)-(k-2)*(b-a)*e
                    d, rem = divmod(k*b*(a-1)*e, den)
                    if rem or d <= max(b, e):
                        continue
                    h = Fraction(a*((k-2)*e-k), (k+2)*e*(a-1))
                    if not Fraction(1, 2) < h < 1:
                        continue
                    lo = 2*max(65, a+d+2, b+e+2)-1
                    sigma = (1+h)/(1-h)
                    if sigma.denominator % 2 == 0 or any(
                            (1-h)**2*z*(lo-2*z+2) >= h*h*lo for z in (a,b)):
                        continue
                    counts[a, 'endpoints'] += 1
                    sizes = c_candidates(a,e,h,ell,lo) & c_candidates(b,d,h,ell,lo)
                    for c in sizes:
                        if c % sigma.denominator:
                            continue
                        counts[a, 'sizes'] += 1
                        S = (c+1)//2
                        B = 1+c*sigma
                        budget = c*(B-k*(S-1))
                        def cost(n):
                            return 8*n*n+k*(4*n-1)
                        for i,jp in derivative_pairs(a,e,h,ell,c):
                            for ip,j in derivative_pairs(b,d,h,ell,c):
                                counts[a, 'joint'] += 1
                                left = i*cost(S-a)+cost(d+1)+j*cost(d)
                                right = ip*cost(S-b)+cost(e+1)+jp*cost(e)
                                assert max(left,right) > budget, (k,S,a,b,d,e)
    return [tuple(counts[a,key] for key in ('endpoints','sizes','joint')) for a in (2,3)]


def divide_series(p, q):
    """First three ordinary Taylor coefficients about the current center."""
    out = []
    for n in range(3):
        out.append(Fraction(p[n]-sum(q[j]*out[n-j] for j in range(1,n+1)), q[0]))
    return out


def local_series(runs, k):
    a,i,s,_,v,j,e = runs
    inv = Fraction(1,i)
    diagonal = -(1-inv)/(2*a)
    norm = ((1-inv)**2/a+inv+inv*inv/s)/(4*a)
    first = [Fraction(1,a)-1, -(1+diagonal)/a, (diagonal+norm)/a]
    r0 = Fraction(1,2*e)
    r1 = Fraction(1,4*e*e*j)
    r2 = (1+Fraction(1,v*j)+Fraction(1,e*j))/(8*e*e*j)
    # R(1-x) = r0-r1*x+r2*x^2. Insert into the last border ratio.
    last = divide_series((2-k+2*k*r0,-2-k*(2*r1+r0),k*(2*r2+r1)),
                         (2+k,-2-k*r0,k*r1))
    return first,last


def check_series():
    from math import comb
    def jet(p, center, sign):
        return [sum(co*comb(j,n)*center**(j-n)*sign**n
                    for j,co in enumerate(p) if j>=n) for n in range(3)]
    for runs in product((1,3), repeat=7):
        for k in (1,4,37):
            w,qr,_ = reflected(runs,k)
            denominator = jet(qr,1,-1)
            assert local_series(runs,k) == (divide_series(jet(w,-1,1),denominator),
                                            divide_series(jet(w,1,-1),denominator))


def eliminate(runs):
    """Return the B-polynomials U,V in A W_0+(c*y*(y+c)-D) W'_k."""
    import sympy as sp
    y,z = sp.symbols('y z')
    w0 = reflected(runs,0)[0]
    w1 = reflected(runs,1)[0]
    P = sp.Poly.from_list(w0[::-1],y)
    V = sp.Poly.from_list([b-a for a,b in zip(w0,w1)][::-1],y)
    c = w0[-2]
    D = w0[-4]-c*w0[-3]
    A = w1[-4]-c*w1[-3]-D
    K = A*P+sp.Poly(c*y*(y+c)-D,y)*V
    u = v = 0
    for coeff in K.all_coeffs():
        u,v = sp.expand(z*v+coeff), sp.expand(u-c*v)
    return z,A,D,sp.Poly(u,z),sp.Poly(v,z)


def check_elimination():
    import sympy as sp
    for runs in ((1,)*7,(2,1,1,1,1,1,1),(21,16,31,9,79,25,56)):
        z,A,D,u,v = eliminate(runs)
        c = 2*sum(runs[::2])-1
        assert u.degree() <= 4 and v.degree() <= 3
        for k in (0,1,17,149):
            w,qr,_ = reflected(runs,k)
            B = Fraction(A*k+D,c)
            x,l = quadratic_remainder(w,c,B)
            assert (u.eval(B),v.eval(B)) == (A*x,A*l)
            assert w[0] == -qr[0] == k*reflected(runs,1)[0][0]
        if sum(runs)==8:
            assert (c,A,D)==(9,57,112)
            assert u.set_modulus(5).gcd(v.set_modulus(5)).degree()==0
            assert (u.set_modulus(5).degree(),v.set_modulus(5).degree())==(4,3)


def probe_survivors():
    """Replay the 22 joint-slope rows of the separate k=13..35 endpoint probe."""
    rows = [
        (18, 68, 16, 24, 27, 18, 1, 100, 1, 5),
        (24, 248, 5, 7, 24, 10, 13, 55, 12, 132),
        (25, 113, 4, 18, 75, 5, 6, 6, 3, 450),
        (25, 105, 4, 19, 95, 5, 6, 11, 3, 418),
        (25, 113, 4, 19, 95, 5, 6, 75, 3, 450),
        (25, 114, 4, 19, 95, 5, 6, 227, 3, 454),
        (25, 2813, 13, 33, 35, 14, 2, 396, 1, 65),
        (28, 158, 5, 9, 28, 8, 12, 54, 10, 735),
        (28, 263, 5, 9, 28, 8, 12, 90, 10, 1225),
        (28, 88, 16, 20, 42, 28, 3, 50, 3, 9),
        (32, 123, 6, 18, 60, 8, 8, 30, 5, 5100),
        (33, 83, 8, 10, 33, 18, 15, 35, 14, 121),
        (33, 248, 8, 10, 33, 18, 15, 105, 14, 363),
        (33, 413, 8, 10, 33, 18, 15, 175, 14, 605),
        (33, 578, 8, 10, 33, 18, 15, 245, 14, 847),
        (33, 743, 8, 10, 33, 18, 15, 315, 14, 1089),
        (33, 193, 28, 70, 99, 33, 2, 2, 1, 14),
        (34, 77, 3, 9, 51, 4, 45, 6, 34, 5780),
        (34, 94, 7, 10, 68, 17, 30, 2, 22, 462),
        (34, 281, 7, 11, 187, 17, 30, 4, 27, 1386),
        (34, 383, 9, 12, 32, 17, 10, 2890, 9, 360),
        (34, 179, 9, 15, 68, 17, 10, 10, 8, 168),
    ]
    box_survivors = []
    for k,S,a,b,d,e,i,j,ip,jp in rows:
        ell = Fraction(k,k+2)
        h = Fraction(a*((k-2)*e-k),(k+2)*e*(a-1))
        c = 2*S-1
        B = 1+c*(1+h)/(1-h)
        assert B.denominator==1 and (i,jp) in derivative_pairs(a,e,h,ell,c)
        assert (ip,j) in derivative_pairs(b,d,h,ell,c)
        assert h*(1-Fraction(1,b))==ell*(2-Fraction(1,d))-1
        budget = c*(B-k*(S-1))
        def cost(n):
            return 8*n*n+k*(4*n-1)
        assert min(i*cost(S-a)+cost(d+1)+j*cost(d),
                   ip*cost(S-b)+cost(e+1)+jp*cost(e)) > budget
        H = divide_series((1+c-B,-2-c,1),(1-c-B,c-2,1))
        def residual(first,t,s,last,u,v):
            F = local_series((first,t,s,1,1,1,1),k)[0]
            L = local_series((1,1,1,1,v,u,last),k)[1]
            return L[2]-sum(F[n]*H[2-n] for n in range(3))
        ma,mb = S-a-d-1,S-b-e-1
        # L2-(H*F)2 increases in s and decreases in v.
        if not (residual(a,i,1,e,jp,mb)<=0<=residual(a,i,ma,e,jp,1) and
                residual(b,ip,1,d,j,ma)<=0<=residual(b,ip,mb,d,j,1)):
            continue
        box_survivors.append((k,S))
        coeff = ell/(4*e*e*jp*jp)
        for s in range(1,ma+1):
            rhs = coeff-residual(a,i,s,e,jp,1)
            if rhs>0:
                v = coeff/rhs
                assert v.denominator!=1 or not 1<=v<=mb
    assert box_survivors==[(24,248),(33,193)]



def real_relaxation():
    """Isolate a positive real solution of the divisor equations off the integer grid."""
    import sympy as sp
    t,z = sp.symbols('t z')
    def core(j):
        return (21,j,31,9,79,25,56)
    samples = [eliminate(core(j)) for j in (1,2,3)]
    # All clique sizes are fixed. The transfer is affine in the chosen
    # independent length, so A*P+(c*z-D)*V is at most quadratic in t.
    polys = [sp.Poly(sp.interpolate([(j+1,row[index].as_expr())
                                     for j,row in enumerate(samples)],t),z)
             for index in (3,4)]
    lo,hi = sp.Rational(39967017,1000000), sp.Rational(39967019,1000000)
    def constant_sign(expr):
        poly = sp.Poly(expr,t)
        assert poly.count_roots(lo,hi)==0
        return sp.sign(poly.eval(lo))
    for poly in polys:
        assert constant_sign(poly.LC()) != 0
    chain = sp.subresultants(polys[0].as_expr(),polys[1].as_expr(),z)
    res = sp.Poly(chain[-1],t)
    assert res.eval(lo)*res.eval(hi)<0
    linear = sp.Poly(chain[-2],z)
    assert linear.degree()==1
    assert constant_sign(linear.eval(55338))*constant_sign(linear.eval(55340))==-1
    A,D = [sp.interpolate([(j+1,row[index]) for j,row in enumerate(samples)],t)
           for index in (1,2)]
    c = 2*sum(core(1)[::2])-1
    assert constant_sign(c*55338-D-93*A)==1
    assert constant_sign(c*55340-D-94*A)==-1

def diagnostics():
    import random
    import sympy as sp
    rng = random.Random(901)
    counts = Counter()
    for n in range(40000):
        limit = (3,12,200,10000)[n%4]
        runs = tuple(rng.randint(1,limit) for _ in range(7))
        k = rng.choice((1,2,3,4,10,100,limit**2))
        S = sum(runs[::2])
        c = 2*S-1
        ns = (S-runs[0],sum(runs[4::2]),runs[-1])
        B,rem = divmod(c*k*(S-1)+sum(t*(8*v*v+k*(4*v-1))
                                     for t,v in zip(runs[1::2],ns)),c)
        if rem:
            continue
        w,qr,_ = reflected(runs,k)
        x,y,z = [m-n for m,n in zip(moments(w,6)[2::2],moments((-B,c,1),6)[2::2])]
        flags = (x<=0,y<=0,z<=0,x*x>6*y,y*y>x*z,y>x*x,z>x*y)
        assert any(flags)
        counts.update(i for i,val in enumerate(flags) if val)
        counts['integral'] += 1
        counts['constant'] += qr[0]%B==0
        if S>=65 and k>=13 and runs[0]>=2:
            counts['gap'] += 1
            assert y>x*x and z>x*y
        if S>=65:
            counts['large'] += 1
            assert z>x*y
    assert [counts[i] for i in range(7)] == [66,125,127,126,138,680,775]
    assert (counts['integral'],counts['constant'],counts['large'])==(902,26,12)

    assert counts['gap']==2

    y = sp.Symbol('y')
    for runs,k,B,expected in [((21,16,31,9,79,25,56),149,50772,0),
                               ((4,59,48,35,77,47,61),45,78202,1),
                               ((24,38,32,11,79,24,57),107,59032,0)]:
        w,qr,_ = reflected(runs,k)
        c = w[-2]
        assert c*B == w[-4]-c*w[-3]
        x,p,z = [m-n for m,n in zip(moments(w,6)[2::2],moments((-B,c,1),6)[2::2])]
        assert min(x,p,z)>0 and x*x<=6*p and p*p<=x*z and p<=x*x and z<=x*p
        if B == 59032:
            assert 2*p <= x*x and 2*z <= x*p and qr[0]%B==54808
        q = sp.Poly.from_list([v*(-1)**i for i,v in enumerate(qr)][::-1],y)
        eps = sp.Rational(1,1000)
        ((al,ah),_),((bl,bh),_) = sp.Poly(y*y+c*y-B,y).intervals(eps=eps)
        hits = 0
        for (lo,hi),mult in q.intervals(eps=eps):
            assert lo*hi>0
            left,right = sorted((abs(lo),abs(hi)))
            if right<bl or left>-al:
                continue
            assert left>bh and right<-ah
            hits += mult
        assert hits==expected


def new_checks():
    sizes = first_cliques()
    print('Small first cliques (endpoint records, integral sizes, joint slopes):',sizes)
    assert sizes == [(9,3,0),(63,7,1)]
    check_series()
    check_elimination()
    real_relaxation()
    probe_survivors()
    diagnostics()
    print('Exact endpoint jets, fixed-core elimination, moment counts and pole bands: OK.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O; assertions must be enabled.')
    with subprocess.Popen([sys.executable,'-B',str(Path(__file__).with_name('verify_r3.py'))]) as baseline:
        new_checks()
        if baseline.wait():
            raise SystemExit('R3 regression failed.')
    print('All exact R4 checks passed.')

