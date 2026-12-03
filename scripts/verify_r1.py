"""Exact R1 checks. All coefficients are Python integers, lowest power first."""
from functools import lru_cache
from itertools import groupby, product
from math import comb


def combine(p, shift, q, scale):
    """(x + shift) p + scale q, with degree(q) <= degree(p)+1."""
    out = [0] * (len(p) + 1)
    for j, a in enumerate(p):
        out[j] += shift * a
        out[j + 1] += a
    for j, a in enumerate(q):
        out[j] += scale * a
    return tuple(out)


def multiply(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return tuple(out)


@lru_cache(None)
def linear_power(shift, k):
    return tuple(comb(k, i) * shift ** (k - i) for i in range(k + 1))


@lru_cache(None)
def core(runs):
    # p = quotient determinant, h = p times the core coronal.
    if not runs:
        return (1,), (), (1,)
    p, h, twins = core(runs[:-1])
    weight, size = runs[-1]
    new_p = combine(p, -weight * (size - 1), h, -size * weight ** 2)
    new_h = combine(h, weight * (size + 1), p, size)
    return new_p, new_h, multiply(twins, linear_power(weight, size - 1))


def eccentric_polys(word):
    n = len(word)
    if '0' not in word[1:]:
        p = combine(linear_power(1, n - 1), 1 - n, (), 0)
        return p, p
    runs = tuple((2 if b == '0' else 0, len(list(g))) for b, g in groupby(word))
    k = runs[-1][1]
    p, h, twins = core(runs[:-1])
    twins = multiply(twins, linear_power(1, k - 1))
    return tuple(multiply(twins, combine(p, 1 - k, h, -v * k)) for v in (1, 0))


def words(n):
    if n == 1:
        yield '0'
    else:
        for middle in product('01', repeat=n - 2):
            yield '0' + ''.join(middle) + '1'


def sweep():
    total = 0
    for n in range(1, 18):
        seen_min, seen_max = set(), set()
        count = 0
        for word in words(n):
            lo, hi = eccentric_polys(word)
            seen_min.add(lo)
            seen_max.add(hi)
            count += 1
        assert len(seen_min) == len(seen_max) == count == (1 if n == 1 else 2 ** (n - 2))
        total += count
        print(f'n={n:2} graphs={count:4} distinct_min={len(seen_min):4} distinct_max={len(seen_max):4}')
    print(f'Exact sweep: {total} connected threshold graphs.')



def charpoly(matrix):
    """Faddeev--LeVerrier, using exact divisions; no symmetry assumption."""
    n = len(matrix)
    rows = [[(j, v) for j, v in enumerate(row) if v] for row in matrix]
    b = [[int(i == j) for j in range(n)] for i in range(n)]
    coeffs = [1]
    for k in range(1, n + 1):
        b = [[sum(v * b[h][j] for h, v in row) for j in range(n)] for row in rows]
        c, rem = divmod(-sum(b[i][i] for i in range(n)), k)
        assert rem == 0
        coeffs.append(c)
        for i in range(n):
            b[i][i] += c
    return tuple(reversed(coeffs))


def adjacency(word):
    return [[int(i != j and word[max(i, j)] == '1') for j in range(len(word))]
            for i in range(len(word))]


def matrix_family(a, b, c, d, adj):
    return [[a * v + c + (b * sum(row) + d if i == j else 0)
             for j, v in enumerate(row)] for i, row in enumerate(adj)]


def direct_checks():

    for n in range(1, 9):
        for word in words(n):
            adj = adjacency(word)
            deg = list(map(sum, adj))
            dist = [[0 if i == j else 2 - v for j, v in enumerate(row)]
                    for i, row in enumerate(adj)]
            ecc = list(map(max, dist))
            direct = []
            for compare in (min, max):
                E = [[v if v == compare(ecc[i], ecc[j]) else 0
                      for j, v in enumerate(row)] for i, row in enumerate(dist)]
                direct.append(charpoly(E))
            assert tuple(direct) == eccentric_polys(word)
            minimum_invariants(word, direct[0])
            for a, b, c, d in [(0, 3, -2, 4), (-2, 2, 3, -1)]:
                got = charpoly(matrix_family(a, b, c, d, adj))
                if a == 0:
                    p = (1,)
                    for v in deg:
                        p = combine(p, -b * v - d, (), 0)
                    expected = tuple(v - (c*(j+1)*p[j+1] if j < n else 0)
                                     for j, v in enumerate(p))
                else:
                    roots = [d+c*n] + [d+b*sum(v >= k for v in deg) for k in range(1,n)]
                    expected = (1,)
                    for root in roots:
                        expected = combine(expected, -root, (), 0)
                assert got == expected
            # Degree peeling reconstructs a canonical word, including isolated tails.
            degrees = deg[:]
            tail = []
            while len(degrees) > 1:
                universal = len(degrees)-1
                if universal in degrees:
                    degrees.remove(universal)
                    degrees = [v-1 for v in degrees]
                    tail.append('1')
                else:
                    degrees.remove(0)
                    tail.append('0')
            assert word == '0'+''.join(reversed(tail))
    print('Full vertex matrices vs. quotient/twin polynomials and degree recovery: n <= 8.')


def cubic(s, t, u):
    return (t*u*(s-1), 1-s-u-t*u, 2-s-u, 1)


def root_product(roots):
    out = (1,)
    for root in roots:
        out = combine(out, -root, (), 0)
    return out


def arithmetic_checks():

    from itertools import product as cartesian
    import sympy as sp
    x, s, t, u, k = sp.symbols('x s t u k')
    C = sp.Matrix([[s-1, 0, u], [0, 0, u], [s, t, u-1]])
    f = x*(x+1)*(x+1-s-u)-t*u*(x+1-s)
    assert sp.expand(C.charpoly(x).as_expr()-f) == 0
    assert cubic(7,5,6) == (180,-42,-11,1)
    assert all((i**3-11*i*i-42*i+180) % 11 for i in range(11))
    for h, u0 in cartesian(range(1,7), range(1,7)):
        neg = u0*h
        t0 = h*(u0*h+u0-1)-1
        if t0 >= 1:
            assert cubic(1,t0,u0) == root_product([0,-neg,neg+u0-1])
    P, V = 3, 1
    for _ in range(12):
        P, V = 161*P+360*V, 72*P+161*V
        h = (P-3)//10
        assert 10*h+3 == P and V*V == 20*h*h+12*h+1
        assert (2*h-1+V)%2 == 0
        assert cubic(2*h+1,2*(h+1),h) == root_product(
            [h,(2*h-1-V)//2,(2*h-1+V)//2])
    assert cubic(169,170,84) == root_product([84,-105,272])
    for s0,t0,u0,k0 in cartesian(range(1,4),repeat=4):
        word = '0'*s0+'1'*t0+'0'*u0+'1'*k0
        qmin = [[2*(s0-1),0,2*u0,k0],[0,0,2*u0,k0],
                [2*s0,2*t0,2*(u0-1),k0],[s0,t0,u0,k0-1]]
        qadj = [[0,t0,0,k0],[s0,t0-1,0,k0],[0,0,0,k0],[s0,t0,u0,k0-1]]
        lo, hi = eccentric_polys(word)
        local = multiply(linear_power(2,s0+u0-2),linear_power(0,t0-1))
        local = multiply(local,linear_power(1,k0-1))
        assert lo == multiply(local,charpoly(qmin))
        cf = tuple(v*2**(3-j) for j,v in enumerate(cubic(s0,t0,u0)))
        assert hi == multiply(local,combine(cf,1-k0,(),0))
        twins = multiply(linear_power(0,s0+u0-2),linear_power(1,t0+k0-2))
        assert charpoly(adjacency(word)) == multiply(twins,charpoly(qadj))
    print('Exact cubic, mod-11 obstruction, two infinite-family identities and quartic quotients: OK.')


def parameter_checks():
    import sympy as sp
    a,b,c,d,s,t,x,r = sp.symbols('a b c d s t x r')
    Q = sp.Matrix([[c*s+b*t+d,(a+c)*t],[(a+c)*s,a*(t-1)+b*(s+t-1)+c*t+d]])
    delta = ((c-b)*s-(a+c)*t+a+b)**2+4*(a+c)**2*s*t
    assert sp.expand(Q.trace()**2-4*Q.det()-delta) == 0
    assert sp.expand(delta.subs(a,-b)-((c-b)*(s+t))**2) == 0
    def pencil(word):
        mat = sp.Matrix(adjacency(word))
        mat += r*sp.diag(*[sum(mat.row(i)) for i in range(len(word))])
        p = mat.charpoly(x).as_expr()
        g = p-(mat+sp.ones(len(word))).charpoly(x).as_expr()
        return p,sp.expand(g)
    p,g=pencil('01101')
    q,h=pencil('00011')
    f=sp.Poly(p-q,x)
    h=sp.Poly(g-h,x)
    v=[f.nth(i) for i in range(6)]
    w=[h.nth(i) for i in range(6)]
    minors=[sp.expand(v[i]*w[j]-v[j]*w[i]) for i in range(6) for j in range(i)]
    divisor=sp.Poly(0,r)
    for value in minors:
        divisor=sp.gcd(divisor,sp.Poly(value,r))
    assert not divisor.is_zero and divisor.eval(1)==0
    assert all(sp.expand(z).subs(r,1)==0 for z in v+w)
    for tail in ('1','01','111','0101','10101'):
        A=adjacency('0110'+tail)
        B=adjacency('0001'+tail)
        assert sorted(map(sum,A)) != sorted(map(sum,B))
        for a0,c0,d0 in [(1,0,0),(-2,5,7),(3,-1,2)]:
            assert charpoly(matrix_family(a0,a0,c0,d0,A)) == charpoly(matrix_family(a0,a0,c0,d0,B))
    print('Split discriminant, exceptional-slope gcd and signless-Laplacian pencil mates: OK.')


def local_multiplicity(p, root):
    """Return the order and the first nonzero Taylor coefficient at root."""
    order = 0
    while True:
        q = [p[-1]]
        for value in reversed(p[:-1]):
            q.append(value + root*q[-1])
        if q[-1]:
            return order, q[-1]
        order += 1
        p = tuple(reversed(q[:-1]))


def minimum_invariants(word, p):
    if '0' not in word[1:]:
        return
    sizes = [len(list(group)) for _,group in groupby(word)]
    m, S, T, k = len(sizes)//2,sum(sizes[::2]),sum(sizes[1:-1:2]),sizes[-1]
    assert local_multiplicity(p, -1)[0] == k-1
    order, lead = local_multiplicity(p, -2)
    assert order == S-m and (lead > 0) == ((T+k-1)%2 == 0)
    nullity = local_multiplicity(p, 0)[0]
    candidates = []
    for count in range(1, len(word)//2+1):
        ind = len(word)-k-order-count
        if ind-count+1 <= nullity <= ind-count+3 and (ind-T)%2==0:
            candidates.append(count)
    assert candidates == [m]


def inverse_factor_test(word):
    """Invert a min polynomial by factoring its reflected product over Q."""
    import sympy as sp
    y = sp.symbols('y')
    X, Y = (y-1)/2, (y+1)/2
    z = X*Y
    p = eccentric_polys(word)[0]
    k = local_multiplicity(p,-1)[0]+1
    order, lead = local_multiplicity(p,-2)
    nullity = local_multiplicity(p,0)[0]
    def counts(m):
        return order+m, len(word)-k-order-m
    possible = []
    for m in range(1,len(word)//2+1):
        S,T = counts(m)
        if T-m+1<=nullity<=T-m+3 and (lead>0)==((T+k-1)%2==0):
            possible.append(m)
    assert len(possible)==1
    m, = possible
    S,T = counts(m)
    char = sp.Poly.from_list(list(reversed(p)),gens=y).as_expr().subs(y,y-1)
    F = sp.cancel(char/(y**(k-1)*(y-1)**T*(y+1)**S))
    H = sp.cancel(z**m*F)
    right = sp.Poly(sp.cancel(16**m*(H*H.subs(y,-y)-
                    k*(k+2)*y*y*z**(2*m-1)/4)/(1-y*y)),y)
    scale, factors = right.factor_list()
    assert scale==1
    L = sp.Matrix([[y-k*sp.S.Half,-k*sp.S.Half],
                   [(y+k*sp.S.Half)*Y/X,-k*sp.S.Half]])
    V = sp.Matrix([[1,-X/Y],[1,1]])
    recovered=[]
    for powers in product(*(range(exp+1) for _,exp in factors)):
        if sum(q.degree()*e for (q,_),e in zip(factors,powers)) != 2*m:
            continue
        W = sp.prod(q**e for (q,_),e in zip(factors,powers))
        if W.nth(2*m-1) != 2*S-1:
            continue
        w = W.as_expr()
        if sp.Poly(w*w.subs(y,-y),y) != right:
            continue
        g = sp.cancel(-(y-1)*w/(4**m*z**m))
        U = L.inv()*sp.Matrix([[F,g],[g.subs(y,-y),F.subs(y,-y)]])*V.inv()
        R = sp.cancel(-U[0,0]/(Y*U[0,1]))
        lengths=[]
        for pos in range(2*m-1):
            term = sp.cancel(1/R if pos%2==0 else -z*R)
            length=term.subs(y,1)
            if not (length.is_Integer and length>0):
                break
            lengths.append(int(length))
            if pos+1<2*m-1:
                R=sp.cancel(1/(1/R-length) if pos%2==0 else R+length/z)
        if len(lengths)==2*m-1 and sum(lengths)+k==len(word):
            candidate=''.join(str(j%2)*l for j,l in enumerate(lengths))+'1'*k
            if eccentric_polys(candidate)[0]==p:
                recovered.append(candidate)
    assert recovered==[word]
    return sorted(q.degree() for q,_ in factors)


def structural_checks():
    from fractions import Fraction
    import sympy as sp
    x, y, z = sp.symbols('x y z')
    s, i, v, j, r, k = sp.symbols('s i v j r k')
    # Work with row coordinates (u,-v/Y); symbolic transfer product.
    def dom(q):
        return sp.Matrix([[1,-q],[0,1]])
    def iso(q):
        return sp.Matrix([[1,0],[q/z,1]])
    V = dom(r)*iso(j)*dom(v)*iso(i)*dom(s)
    S, T = s+v+r, i+j
    A2, C3 = i*(v+r)+j*r, i*v*j
    B3 = i*(v+r)*s+j*r*(s+v)
    expected = sp.Matrix([
        [1-A2/z+C3*r/z**2,-S+B3/z-C3*s*r/z**2],
        [T/z-C3/z**2,1-(S*T-A2)/z+C3*s/z**2]])
    assert (V-expected).applyfunc(sp.expand) == sp.zeros(2)
    h = sp.symbols('h')
    f = lambda a,b,c: x*(x+1)*(x+1-a-c)-b*c*(x+1-a)
    assert sp.expand(f(1,h*(r*h+r-1)-1,r)-x*(x+r*h)*(x-r*h-r+1)) == 0
    assert sp.expand(f(2*h+1,2*(h+1),h)
                     -(x-h)*(x*x-(2*h-1)*x-4*h*(h+1))) == 0
    assert 161**2-5*72**2 == 1
    # Reconstruct the rational ratio from spectral data at paired points of z=x(x+1).
    for n in range(2,7):
        for word in words(n):
            runs = [len(list(group)) for _,group in groupby(word)]
            blocks = len(runs)//2
            zeros = sum(runs[::2])
            poly = charpoly(adjacency(word))
            # With fixed inertia mask, split the normalized characteristic polynomial.
            points_u, points_v = [], []
            for sample in range(1,blocks+2):
                def normalized(t0):
                    value = sum(c*t0**j for j,c in enumerate(poly))
                    return Fraction(value,t0**zeros*(t0+1)**(n-zeros))
                a, b = normalized(sample),normalized(-1-sample)
                value_v = (b-a)/(Fraction(1,sample)+Fraction(1,sample+1))
                value_u = a+value_v/(sample+1)
                at = sample*(sample+1)
                points_u.append((at,value_u*at**blocks))
                points_v.append((at,value_v*at**blocks))
            numerator = sp.interpolate(points_u,z)
            denominator = sp.interpolate(points_v,z)
            R = sp.cancel(numerator/denominator)
            for left,right in zip(runs[::2],runs[1::2]):
                assert -sp.cancel(z*R).subs(z,0) == left
                R = sp.cancel(R+left/z)
                assert sp.cancel(1/R).subs(z,0) == right
                reciprocal = sp.cancel(1/R-right)
                if reciprocal != 0:
                    R = sp.cancel(1/reciprocal)
    print('Adjacency inverse, five-run transfer coefficients and symbolic family factorizations: OK.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O; assertions must be enabled.')
    sweep()
    direct_checks()
    arithmetic_checks()
    parameter_checks()
    structural_checks()
    assert inverse_factor_test('0010001011001') == [8,8]
    inverse_factor_test('01010101')
    print('Reflected factorization and exact recovery of two four-pair words: OK.')
    print('All exact checks passed.')
