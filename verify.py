#!/usr/bin/env python3
"""Reproducible auxiliary tests for PROOF.md. Python 3, standard library only.

Exact groups use integers or fractions. The numerical groups are diagnostics.
No external data, network, shell, environment settings or Python asserts.
"""
from bisect import bisect_right
from fractions import Fraction as F
from math import atan, atan2, comb, cos, e, exp, fsum, isfinite, isqrt, pi, sin, sqrt
from itertools import combinations, product
from functools import lru_cache


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def close(x, y, tol, name):
    check(isfinite(x) and isfinite(y) and abs(x-y) <= tol,
          f"{name}: {x!r}, expected {y!r} within {tol}")


def pair(j, extra):
    if extra:
        u, q = F(1, 512*2**(j-1)), F(11, 16)
        return q-79*u, q-61*u, q-59*u, q-41*u, j*j+1
    r = F(1, 64*2**j)
    b = F(15, 32*2**(j-1))
    return b*(1+r)/2, b, F(1, 2)+3*r, F(1, 2)+4*r, j*j


def intervals():
    half, q = F(1, 2), F(11, 16)
    initial = pair(1, False)
    check(initial[1]/initial[2] == F(60, 67), "old top")
    new = pair(1, True)
    check(new[0]/new[3] == F(273, 311) < F(60, 67), "bridge")
    gaps = [(initial[1], half), (initial[3], new[0]), (q, F(3, 4))]
    ids = set()
    for j, extra in product(range(1, 257), (False, True)):
        a, b, c, d, m = pair(j, extra)
        A, B, C, D, _ = pair(j+1, extra)
        check(m not in ids and 0 < a < b < c < d < q, "row")
        ids.add(m)
        check(a/d < B/C and A/D < b/c, "strict neighbor overlap")
        if extra:
            check(d < A and a/d < A/D and b/c < B/C, "new order")
            local = [(b, c), (d, A)]
            u = F(1, 512*2**(j-1))
            check(c/b-1 == 2/(352*F(2**(j-1))-61), "inner ratio")
            check(A/d-1 == 3/(704*F(2**(j-1))-82), "outer ratio")
            check(c-b == 2*u and A-d == 3*u/2, "new widths")
        else:
            check(B < a and D < c and A/D < a/d and B/C < b/c, "old order")
            local = [(B, a), (D, c)]
            r = F(1, 64*2**j)
            check(a/B-1 == r and c/D-1 == F(1, 2**(j+5)+2), "old ratios")
            check(d-(1+r)*C == r*(2-3*r/2), "old overlap identity")
        for lo, hi in local:
            check(hi-lo >= F(1, 2**(2*j+8)) and lo >= F(1, 2**(j+2)),
                  "gap lower bounds")
        gaps.extend(local)
    rates = {(b-a)/b for a, b in gaps}
    check(len(rates) == len(gaps) == 1027, "flat exponential rates")
    for r in [F(1, 2**200), F(1, 2), F(60, 67), F(273, 311),
              F(99, 100), 1-F(1, 2**200)]:
        check(any(max(c, a/r) < min(d, b/r)
                  for j in range(1, 257) for extra in (False, True)
                  for a, b, c, d, _ in [pair(j, extra)]), "ratio test")
    # Formal coefficients of 1 and e^{-m}, including multiple sheets per row.
    successes = 0
    for multiplicities in product(range(4), repeat=6):
        terms = [0, 0]
        for n, (slot, sign) in zip(multiplicities,
                                  [(0,-1), (0,-1), (0,1), (1,1), (1,-1), (1,1)]):
            terms[slot] += n*sign
        a, b, c, d, f, g = multiplicities
        check((terms == [0,0] and sum(multiplicities) % 2 == 0)
              == (a+b == c and d+g == f), "formal balance")
        successes += terms == [0,0]
    word = "PPSS"
    check(all(word != word[:k]*(4//k) for k in (1,2)), "primitive countercheck")
    prefixes = [(i%2, w.count('P')-w.count('S')) for i in range(1,5)
                for w in [word[:i]]]
    check(prefixes == [(1,1), (0,2), (1,1), (0,0)], "word prefixes")
    check(2*26 < 3*24 and 2*(1-q) > q*(1+q)/32 and 2*q*q < 1,
          "time and closed-neighbor margins")
    print(f"PASS exact intervals: 512 rows, {len(rates)} rates, 4096 count vectors, "
          f"{successes} balanced (including empty), PPSS")


def bounds():
    check(8*(4+8) <= 96 and 8*(310+620+2*8*96) < 2**15, "switch derivatives")
    check(max(7*j-j*j for j in range(32)) == 12, "derivative exponent")
    for j in range(1, 80):
        ell = F(1, 2**(j+2))
        u = F(1, 2**(j*j))
        a, b, c = u, 2**(15+2*j)*u, 2**(31+4*j)*u
        check(max(a/ell, b/(2*ell**2)+a/(2*ell**3),
                  c/(4*ell**3)+3*b/(4*ell**4)+3*a/(4*ell**5)) + 256 < 2**56,
              "shrinking gaps")
    ell, width = F(15,32), F(1,512)
    check(2**15/width**2/(4*ell**3)+3*96/width/(4*ell**4)
          +3/(4*ell**5)+256 < 2**56, "compact transitions")
    t = F(7,16)
    check(2/t < 8 and 2*(F(1,2)*2/t+1/t**2) < 32
          and 2*(F(1,4)*4/t+2/t**2+2/t**3) < 256, "background derivatives")
    l = F(11,16)
    check(8*(2**15*16**2/(4*l*l)+96*16/(4*l**3))
          +2*32*96*16/(2*l)+256 < 2**56, "last interpolation")
    # pi cancels from the Abel norm. Else use 3 < pi < 4.
    h, delta = F(4, 2**100), F(1, 2**42)
    check(F(2*2**56, 2**100) < delta, "Abel norm")
    check(max(4*delta/(1-delta)**3+4*delta+h*h, 2*delta/(1-delta)**3+h*h)
          < F(1, 2**36), "curvature")
    check(2*delta+16*h < F(3,25), "flight time")
    check(16*h+3*2**56*h < F(1,64), "additive time derivative bound")
    for d in range(3, 151):
        g = F(d, 2*(d-1))
        check(d*(1-2*g)+2*g == 0 and g <= F(3,4), "physical endpoint")
        check((g == F(d,d+1)) == (d == 3), "range discrepancy")
    for k in range(1, 25):
        # Abel inverse of F(x)=(1-x)^k on [0,1], followed by forward beta.
        # B(1/2,k)/pi^{0}, B(1/2,k+1/2)/pi by the beta recurrence.
        b1, b2 = F(2), F(1,2)
        for i in range(1,k):
            b1 *= F(2*i,2*i+1)
            b2 *= F(2*i+1,2*i+2)
        check(k*b1*b2 == 1, "Abel moment")
    print("PASS exact scale, curvature and time budgets, physical endpoints, 24 Abel moments")


def tr(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in tr(b)] for row in a]


def diag(v):
    return [[x if i == j else 0 for j in range(len(v))] for i,x in enumerate(v)]


def eye(n):
    return diag([F(1)]*n)


def inverse(a):
    n = len(a)
    rows = [[F(x) for x in l+r] for l,r in zip(a,eye(n))]
    for i in range(n):
        k = next(k for k in range(i,n) if rows[k][i])
        rows[k], rows[i] = rows[i], rows[k]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return [r[n:] for r in rows]


def neg(a):
    return [[-x for x in row] for row in a]


def refl(make, weights):
    r = neg(mul(inverse(make(1)), make(-1)))
    check(mul(tr(r),mul(diag(weights),r)) == diag(weights), "flux conservation")
    return r


def elasticity():
    tests = 0
    for dim in (3,4,5,8):
        for p,a,b in [(F(2,5),F(3,4),F(9,5)), (F(3,7),F(6,5),F(3,2)),
                      (F(2),F(1),F(2)), (F(0),F(1),F(3)), (F(3),F(1),F(2))]:
            lam = (p*p+b*b)/(p*p+a*a)-2
            delta = b*b-p*p
            weights = [a,b]+[b/(p*p+b*b)]*(dim-2)
            for free in (False, True):
                def matrix(z):
                    cols = []
                    for j in range(dim):
                        u = ([p,z*a]+[0]*(dim-2) if j == 0 else
                             [-z*b,p]+[0]*(dim-2) if j == 1 else eye(dim)[j])
                        k = [p,z*(a if j == 0 else b)]+[0]*(dim-2)
                        dot = sum(x*y for x,y in zip(u,k))
                        if free:
                            u = [k[1]*x+u[1]*y+(lam*dot if i == 1 else 0)
                                 for i,(x,y) in enumerate(zip(u,k))]
                        cols.append(u)
                    return tr(cols)
                r = refl(matrix, weights)
                q = (16*p*p*a*b*delta**2/(delta**2+4*p*p*a*b)**2 if free
                     else 4*p*p*a*b/(p*p+a*b)**2)
                for j in range(dim):
                    trace = sum(r[0][i]*r[i][0] for i in range(1,dim)) if j == 0 else r[j][0]*r[0][j]
                    check(trace == (-q if j < 2 else 0), "projected product")
                    if j >= 2:
                        check(r[j][j] == (1 if free else -1), "SH reflection")
                tests += 1
    c,d = F(67,128), F(68,128)
    l,r,_,_,_ = pair(1,False)
    check(l < c/2 and d/2 < r, "full numerical band")
    check(F(1,4)<c*c<d*d<F(3,10) and (1-d*d)*(4-d*d)>F(9,4)
          and (1-c*c)*(4-c*c)<4 and 3 < 4-2*d*d < 4-2*c*c < 4, "witness")
    def qfun(x):return 4*x/(1+x)**2
    check(qfun(F(1,8)) == F(32,81) and qfun(F(3,32)) == F(384,1225), "q floors")
    check(min(F(32,81),F(384,1225),F(22,78)) > F(1,4), "strict margins")
    check((d*d-c*c)*F(4,8)*F(1,2)*F(1,4)**2 == F(135,1048576), "retained coefficient")
    print(f"PASS exact elasticity: {tests} full matrix solves, both cyclic cuts, SH and retained coefficient")


def systems():
    # Columns span indecomposable W with a vanishing (0,2) projection entry.
    u = [[1,0],[1,1],[0,1],[1,-1]]
    def kernel(z):
        return mul(mul(u,inverse(mul(tr(u),mul(diag(z),u)))),tr(u))
    check(kernel([1]*4)[0][2] == 0, "missing direct edge")
    z = [F(3,2),F(9,7),F(2,5),F(8,11)]
    k = kernel(z)
    r = [[2*k[i][j]*z[j]-int(i==j) for j in range(4)] for i in range(4)]
    check(mul(r,r) == eye(4) and mul(tr(r),mul(diag(z),r)) == diag(z), "projection flux")
    check(all(r[i][j]*r[j][i]>0 for i,j in combinations(range(4),2)), "induced transitions")
    for j in range(4):
        z1 = z.copy()
        z1[j] += F(1,7)
        nxt = kernel(z1)
        check(all(nxt[a][b]-k[a][b] == -F(1,7)*k[a][j]*nxt[j][b]
                  for a,b in product(range(4),repeat=2)), "resolvent identity")
    # Four speed blocks of ranks 1,2,2,1. Represent Gaussian rationals
    # by real 2x2 matrices, so that adjoints are ordinary transposes.
    # The closed first block sees the second, but not the third and fourth.
    def sub(a,b):
        return [[x-y for x,y in zip(l,r)] for l,r in zip(a,b)]
    zc = diag([0,0,2,2,2,2,3,3,3,3,4,4])
    zc[0][1], zc[1][0] = -1, 1
    uc = [[0]*6 for _ in range(12)]
    for j in range(3):
        uc[4*j][2*j] = uc[4*j+1][2*j+1] = 1
        uc[4*j+2][2*j+1], uc[4*j+3][2*j] = -1,1
    kc = mul(mul(uc,inverse(mul(tr(uc),mul(zc,uc)))),tr(uc))
    check(sub(kc,tr(kc)) == mul(tr(kc),mul(sub(tr(zc),zc),kc)),
          "compression adjoint identity")
    check(kc[2][3] != kc[3][2] and
          all(kc[i][j] == kc[j][i] for i,j in product(range(6,12),repeat=2)),
          "open block asymmetry and protected endpoints")
    check(sum(kc[i][j]*kc[j][i] for i in range(6,10) for j in range(10,12))
          == F(2,49), "rank-two to rank-one complex cyclic trace")
    # Two changes give exactly two labels. With three or more changes
    # the sum of the changed edge weights is bounded by twice the cost.
    speeds = [F(1,12), F(2), F(7), F(1000000)]
    for word in product(range(4),repeat=6):
        changes = [(a,b) for a,b in zip(word,word[1:]+word[:1]) if a!=b]
        if len(changes)==2:
            check(len(set(word))==2, "two changes")
        if len(changes)>=3:
            check(2*sum(speeds[i] for i in word)>=
                  3*min(speeds[i]+speeds[j] for i,j in changes), "edge time")
    for dim in range(3,11):
        for n in range(1,30):
            check(comb(dim+n-2,n) > n, "wall jet ranks")
    # Scalar coefficient transported by symplectic blocks at successive folds.
    fac, increment, total = F(1), F(0), F(0)
    for a,k in [(F(4,7),F(9,4)),(F(1,3),F(16,25)),(F(5,2),F(25,9))]:
        increment -= a*fac
        total += a*fac**3
        check(fac**2*increment == -total, "fold recurrence")
        increment /= k
        fac *= F(isqrt(k.numerator), isqrt(k.denominator))
    print("PASS exact projections, closed channels, 4096 cycles, wall jet ranks and grazing signs")


def contractions():
    for j in range(1,33):
        m = 2**(4*j)
        delta, width = F(1,m), F(1,2**(6*j))
        check(m*(width+delta**3/width)==F(2,2**(2*j)), "squared loss scaling")
    # Noncommuting positive contractions including rank-one projections.
    matrices = [[[F(1),0],[0,0]], [[F(1,2),F(1,2)],[F(1,2),F(1,2)]],
                [[F(4,5),F(-1,5)],[F(-1,5),F(3,5)]], [[0,0],[0,F(1)]]]
    u = [F(4,5),F(3,5)]
    def apply(k,x):return [sum(a*b for a,b in zip(row,x)) for row in k]
    for sequence in product(matrices,repeat=5):
        v, cost = u, 0
        for k in sequence:
            cost += sum(a*(a-b) for a,b in zip(u,apply(k,u)))
            v = apply(k,v)
        check(sum((a-b)**2 for a,b in zip(u,v)) <= cost, "contraction loss")
    print("PASS exact noncommuting cutoff tests: 1024 products")


def cross(x,y):
    return [x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3)]


def maxwell():
    # Coordinates t, inward N, b.  Construct physical waves from the curls.
    for p,et,er,na,nb in [(F(3),F(25),F(225,16),F(4),F(3)),
                          (F(3),F(25),F(25),F(4),F(4)),
                          (F(3),F(25),F(900,19),F(4),F(9,2))]:
        check(na**2+p*p == et and nb**2/et+p*p/er == 1, "Fresnel roots")
        a,b = na,nb/et
        for c,s in [(1,0),(0,1),(F(3,5),F(4,5)),(F(-5,13),F(12,13))]:
            def boundary(z):
                cols = []
                for ordinary in [True,False]:
                    k = [p,z*(na if ordinary else nb),F(0)]
                    eps = [et,er,et]
                    if ordinary:
                        electric = [0,0,F(1)]
                        magnetic = cross(k,electric)
                    else:
                        magnetic = [0,0,F(1)]
                        electric = [-x/y for x,y in zip(cross(k,magnetic),eps)]
                    check(cross(k,electric)==magnetic and
                          cross(k,magnetic)==[-x*y for x,y in zip(eps,electric)], "Maxwell equations")
                    val = [c*x+s*y for x,y in zip(electric,magnetic)]
                    cols.append([val[2],val[0]])
                return tr(cols)
            r = refl(boundary,[a,b])
            Q = 4*c*c*s*s*a*b/(c*c*b+s*s*a)**2
            check(mul(r,r)==eye(2) and r[0][1]*r[1][0]==Q and
                  (Q>0)==bool(c*s), "PEMC conversion")
    # Exact characteristic polynomial of the six-dimensional completion
    # at selected covectors, checked by a decomposition into the two blocks.
    for et,er,mu in [(2,3,5),(5,2,1),(3,3,2)]:
        eps = diag(list(map(F,[et,et,er])))
        for k in [[1,2,3],[0,0,2],[3,1,0]]:
            skew = tr([cross(k,x) for x in eye(3)])
            kcol = [[F(x)] for x in k]
            kk = mul(kcol,tr(kcol))
            eo = F(sum(x*x for x in k),mu*et)
            ee = F(et*(k[0]**2+k[1]**2)+er*k[2]**2,mu*et*er)
            mats = [eps,diag([F(mu)]*3)]
            for j,beta in enumerate([F(1,mu*et*er),F(1,mu*mu*et)]):
                m1 = mul(mul(inverse(mats[j]),skew),mul(inverse(mats[1-j]),skew))
                m2 = mul(kk,mats[j])
                a = [[beta*y-x for x,y in zip(row1,row2)] for row1,row2 in zip(m1,m2)]
                def shift(t):return [[x-t*int(i==l) for l,x in enumerate(row)] for i,row in enumerate(a)]
                check(mul(shift(eo),shift(ee)) == diag([0]*3) and
                      sum(a[i][i] for i in range(3)) == eo+ee+[ee,eo][j], "gauge ranks")
    print("PASS exact Maxwell curls, PEMC flux, PEC/PMC zero and completion ranks")



@lru_cache(None)
def nodes(n):
    result = []
    for i in range(n//2):
        x = cos(pi*(i+.75)/(n+.5))
        for _ in range(30):
            v0,v1 = 1.,x
            for k in range(2,n+1):
                v0,v1 = v1,((2*k-1)*x*v1-(k-1)*v0)/k
            dv = n*(v0-x*v1)/(1-x*x)
            y = x-v1/dv
            if abs(y-x)<2.e-16:
                break
            x = y
        weight = 2/((1-x*x)*dv*dv)
        result.extend(((x,weight),(-x,weight)))
    check(len(result)==n, "even quadrature order")
    return result


def quad(f,a,b,n=64):
    if b <= a:
        return 0.
    mid,r = (a+b)/2,(b-a)/2
    return r*fsum(w*f(mid+r*x) for x,w in nodes(n))


def rayleigh_and_area():
    worst = 0.
    for g in (F(1,100),F(1,4),F(49,100),F(1,2),F(51,100),F(2,3),F(99,100)):
        coeff = [-16*(1-g),8*(3-2*g),-8,1]
        deriv = [(j+1)*v for j,v in enumerate(coeff[1:])]
        check([a-b+c-int(i==0) for i,(a,b,c) in enumerate(
            zip(deriv+[0],[0]+deriv,coeff))]==[7,-16,11,-2], "Rayleigh identity")
        def poly(x):return sum(v*x**j for j,v in enumerate(coeff))
        lo,hi = F(0),F(1)
        for _ in range(82):
            mid = (lo+hi)/2
            if poly(mid)<0:lo=mid
            else:hi=mid
        check(poly(lo)<0<=poly(hi) and hi-lo==F(1,2**82), "exact root interval")
        g,t = float(g),float((lo+hi)/2)
        close((2-t)**2,4*sqrt((1-g*t)*(1-t)),3.e-14,"unsquared secular equation")
        for d in (3,5):
            k = d-1
            def integrand(u,free):
                x2 = g+(1-g)*sin(u)**2
                H = (1-g)*sin(u)*cos(u)
                angle = atan2(4*x2*H,(2*x2-1)**2) if free else atan2(H,x2)
                return angle*x2**((k-2)/2)*H
            # Boundary layers at g near 1/2 are resolved by geometric splits.
            cuts = [0.]+[2.**i for i in range(-19,1)]+[pi/2]
            def correction(free):
                return 4*k/pi*fsum(quad(lambda u:integrand(u,free),a,b,40)
                                    for a,b in zip(cuts,cuts[1:]))
            nd = -(g**(k//2)+d-1+correction(False))
            nf = 4*t**(-k//2)+d-3-g**(k//2)-correction(True)
            if d == 3:
                refd = -(2*g*g+g+3)/(1+g)
                reff = (2*g*g-3*g+3)/(1-g)
            else:
                refd = -(7*g**4+12*g**3+6*g*g+36*g+19)/(4*(1+g)**2)
                reff = (-7*g**4+12*g**3+14*g*g-36*g+21)/(4*(1-g)**2)
            for v,y in [(nd,refd),(nf,reff)]:
                worst = max(worst,abs(v-y)/(1+abs(y)))
                close(v,y,3.e-11*(1+abs(y)), "area closed forms")
    print(f"PASS Rayleigh identity and 7 rational brackets; numerical d=3,5 areas, scaled error {worst:.2e}")


def switch(x):
    if x<=0:return 0.
    if x>=1:return 1.
    z = 1/x-1/(1-x)
    if z>700:return 0.
    if z<-700:return 1.
    return 1/(1+exp(z))


def switch_prime(x):
    if not 0<x<1:return 0.
    w = switch(x)
    return w*(1-w)*(1/(x*x)+1/(1-x)**2)


def forward_inverse(fprime,knots,p,n):
    # Forward Abel kernel at p^2 applied to b, computed as a *nested*
    # quadrature.  x=y+z^2 and y=p^2+u^2 resolve the square roots.
    cuts = sorted(set([p*p]+[x*x for x in knots if x>p]))
    def inv(y):
        seg = [0.]+[sqrt(x-y) for x in cuts if x>y]
        return -2/pi*fsum(quad(lambda z:fprime(y+z*z),a,b,n)
                          for a,b in zip(seg,seg[1:]))
    seg = [sqrt(max(0.,x-p*p)) for x in cuts]
    return 2*p*fsum(quad(lambda u:inv(p*p+u*u),a,b,n)
                    for a,b in zip(seg,seg[1:]))


def metric_check():
    h = pi*2**-100
    def base(l):
        return 2*atan(h*l/sqrt(1-l*l))/h
    def baseprime(l):
        return 2/(sqrt(1-l*l)*(1-l*l+h*h*l*l))
    # At these two witnesses the only infinite list to the right with
    # appreciable amplitude is the first high list. The diagnostic truncates
    # both high lists after j=5 and joins their last value to zero.
    intervals = []
    for j in range(1,6):
        a,b,c,d,m = pair(j,False)
        if j == 1:
            intervals.append((float(a),float(b),-exp(-m)))
        intervals.append((float(c),float(d),exp(-m)))
        a,b,c,d,m = pair(j,True)
        intervals.extend([(float(a),float(b),-exp(-m)),(float(c),float(d),exp(-m))])
    intervals.extend([(.5,.5,0.),(11/16,11/16,0.)])
    intervals.sort()
    knots = [x for a,b,w in intervals for x in [a,b]]+[.75]
    starts = [a for a,b,w in intervals]
    def fprime(x):
        l = sqrt(x)
        if l>=.75:return 0.
        if l>11/16:
            t = (l-11/16)*16
            g,gp = -switch(t)*base(l),-switch(t)*baseprime(l)-16*switch_prime(t)*base(l)
        else:
            idx = bisect_right(starts,l)-1
            _,y,val = intervals[idx]
            if l<=y:
                g,gp = val,0.
            else:
                a,_,w = intervals[idx+1]
                t = (l-y)/(a-y)
                g = val+(w-val)*switch(t)
                gp = (w-val)*switch_prime(t)/(a-y)
        return ((gp+baseprime(l))*l-(g+base(l)))/(2*l**3)
    p = 135/256
    # Ignore tails below the selected p, but resolve all order-one gaps.
    out = []
    for l in (p,p/2):
        out.append(forward_inverse(fprime,knots,l,40)-base(l))
    close(out[0],1/e,1.e-7,"inverse high")
    close(out[1],-1/e,1.e-7,"inverse low")
    print("PASS numerical nested Abel inversion, scaled defects %.10f %.10f"%tuple(out))


def crystal():
    # Numerically integrate the two unmodified angles in a regular variable:
    # x^2 = t^2+(K^{-1}-t^2) sin^2(v), t+h*t^3=p at the inner turn.
    def theta2(p,h,u):
        K = 1-h*h
        t = p
        for _ in range(6):
            t -= (t+u*t**3-p)/(1+3*u*t*t)
        top = atan2(sqrt(K*(1-t*t)),h)
        def integrand(v):
            x2 = t*t+(1/K-t*t)*sin(v)**2
            w = 1+2*u*(x2+t*t)+u*u*(x2*x2+x2*t*t+t**4)
            return 2*p/(sqrt(K*w)*x2*(1+u*x2))
        return quad(integrand,0.,top,40)
    def theta1(p,h):
        return pi-2*atan2(h*p,sqrt(1-p*p))
    for p in (.3,.5,.7):
        h = 2.**-15
        close(theta2(p,h,0.),theta1(p,h),1.e-13,"round background")
        slopes = [(theta2(p,u,u)-theta1(p,u))/u for u in (h,h/2)]
        close(2*slopes[1]-slopes[0],-2*pi*p,5.e-7,"cubic derivative")
    h,delta = 2.**-14/e,1/48
    center = .5
    def cutoff(p):return switch((delta-abs(p-center))*2/delta)
    def psi(p):
        if not 1/8<p<1/4:return 0.
        t = (p-1/8)*8
        return exp(-1/(t*(1-t)))
    scale = quad(psi,1/8,1/4,96)
    def corrections(p):
        ch = cutoff(p)
        if not ch:return 0.,0.
        return (ch*(pi+pi*h/2-theta1(p,h)),ch*(pi-pi*h/2-theta2(p,h,h)))
    knots = [1/8,1/4]+[center+j*delta/2 for j in (-2,-1,1,2)]
    def integrate(f,n):
        return fsum(quad(f,a,b,n) for a,b in zip(knots,knots[1:]))
    def difference(p):
        f1,f2 = corrections(p)
        return f2-f1
    mass = integrate(difference,64)
    def gd(p):return difference(p)-psi(p)*mass/scale
    close(integrate(gd,80),0.,1.e-14,"common radial length")
    for p in [center-delta/3,center,center+delta/3]:
        f1,f2 = corrections(p)
        close(theta1(p,h)+f1+theta2(p,h,h)+f2,2*pi,1.e-14,"paired angles")
    # Analytic beta identity is in the proof. This separate numerical
    # stress test samples the difference of the two inverse derivatives.
    def fprime(x):
        p=sqrt(x)
        if not (knots[0]<p<knots[1] or knots[2]<p<knots[-1]):return 0.
        step = 2.e-5
        gp = (gd(p-2*step)-8*gd(p-step)+8*gd(p+step)-gd(p+2*step))/(12*step)
        return (gp*p-gd(p))/(2*p**3)
    def diff_b(s):
        cuts = [0.]+[sqrt(x*x-s*s) for x in knots if x>s]
        return -2/pi*fsum(quad(lambda z:fprime(s*s+z*z),a,b,48)
                          for a,b in zip(cuts,cuts[1:]))
    sizes=[abs(diff_b(s))/h for s in [0,.1,.18,.27]+[.47+i*.001 for i in range(53)]]
    check(max(sizes)<3/(1+h)**3,"sampled radial ordering")
    print(f"PASS numerical crystal first variation, paired angles, compensator, max sampled |D2-D1|/h {max(sizes):.6f}")


def main():
    for test in (intervals,bounds,elasticity,systems,contractions,maxwell,
                 rayleigh_and_area,metric_check,crystal):
        test()
    print("PASS: 9 groups. Finite algebra and numerical diagnostics only.")


if __name__=="__main__":
    main()

