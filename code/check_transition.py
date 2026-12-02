"""Rigorous signs for the lift comparison, plus the corner-projection census."""
from functools import cache
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from enclosures import Interval, box, SCALE

third = Q(1,3)
half = Q(1,2)
end = Q(1,6)
root3 = box(3).sqrt()
g = root3/4

def values(k, x):
    k = box(k)
    d = half - k
    a = (3*k*k + d*d*x).sqrt()
    b = (3+x).sqrt()
    c = (3*k*k-k+Q(3,4)+d*d*x).sqrt()
    f = a + d*b/2 + 3*c/2
    fk = (3*k-d*x)/a - b/2 + 3*(6*k-1-2*d*x)/(4*c)
    twice_fx = d*d/a + d/(2*b) + 3*d*d/(2*c)
    return f, fk, twice_fx

@cache
def costs(length):
    x = box(1/(length*length))
    low, high = Q(0), end
    for _ in range(40):
        k = (low+high)/2
        _, derivative, _ = values(k,x)
        if derivative.lo > 0:
            high = k
        elif derivative.hi < 0:
            low = k
        else:
            break
    k = (low+high)/2
    f, deriv, _ = values(k,x)
    # Every tangent supports the entire convex objective on this interval.
    lower = f.lo + min((deriv*(-k)).lo,(deriv*(end-k)).lo)
    best = Interval(lower, f.hi)
    split = 3*g+(g*g+x).sqrt()
    return best, split

def slabs(lo,hi,positive):
    al,bl = costs(lo)
    ah,bh = costs(hi)
    # Both reciprocal radii decrease as the permitted height increases.
    if (ah.lo>bl.hi if positive else al.hi<bh.lo):
        return 1
    assert hi-lo > Q(1,10**8)
    mid = (lo+hi)/2
    return slabs(lo,mid,positive)+slabs(mid,hi,positive)

def crossing():
    left,right = Q(17,4),Q(9,2)
    print("monotone comparison slabs [1,4.25], [4.5,40]:",
          slabs(Q(1),left,False),slabs(right,Q(40),True))
    x = box(1/right**2,1/left**2)
    assert values(Q(8,100),x)[1].hi < 0 < values(Q(95,1000),x)[1].lo
    k = box(Q(8,100),Q(95,1000))
    derivative = values(k,x)[2] - 1/(g*g+x).sqrt()
    assert derivative.hi < 0
    print("2*d(F-S)/dx on crossover strip, enclosing interval:",
          derivative.lo/SCALE, derivative.hi/SCALE)
    for length,sign in [(Q("4.366674354"),-1),(Q("4.366674356"),1)]:
        a,b = costs(length)
        diff = a-b
        assert (diff.hi<0 if sign<0 else diff.lo>0)
        print("crossover bracket sign",str(length),sign)
    for length in (Q("1.72107697"),Q("1.72107699")):
        x=box(1/length**2)
        val=(3+x).sqrt()+3*x/(6+x).sqrt()+(4*x-6)/(3+4*x).sqrt()
        assert (val.lo>0 if length<Q("1.72107698") else val.hi<0)
    print("first transition bracket: 1.72107697 < L* < 1.72107699")

def census():
    corners = list(product((-1,1),repeat=3))
    examples = [(0,1,2,4,3),(0,1,2,5,6),(0,3,5,6,7)]
    maps = [{j:corners.index(tuple(s[i]*c[p[i]] for i in range(3)))
             for j,c in enumerate(corners)} for s in corners for p in permutations(range(3))]
    orbits = [{tuple(sorted(m[j] for j in rep)) for m in maps} for rep in examples]
    assert sum(map(len,orbits))==56 and len(set.union(*orbits))==56
    parities = [{j for j,v in enumerate(corners) if v[0]*v[1]*v[2]==p} for p in (-1,1)]
    for a in combinations(range(8),4):
        if set(a) not in parities:
            assert any(set(a)<set(b) for b in (orbits[0]|orbits[1]))
    print("five-projection orbit sizes (two exclusions, regular plus opposite):",
          *(len(o) for o in orbits))
    data = [
        (examples[0],[-1,1,1,0],[[-71,-49,-49],[-23,-58,77],[-23,77,-58],[99,0,0]]),
        (examples[1],[0,-1,1,1],[[0,-70,-70],[-51,19,83],[-51,83,19],[88,-32,32]])]
    for rep,w,D in data:
        P=[corners[j] for j in rep]
        assert sum(w)==1
        assert all(sum(w[i]*P[i][j] for i in range(4))==P[4][j] for j in range(3))
        dual_sum=[sum(w[i]*D[i][j] for i in range(4)) for j in range(3)]
        assert all(sum(v*v for v in row)<=10000 for row in D+[dual_sum])
        # Twice the four barycentric gradients, in vertex order.
        N=([[-1,-1,-1],[0,0,1],[0,1,0],[1,0,0]] if rep==examples[0]
            else [[0,-1,-1],[-1,0,1],[0,1,0],[1,0,0]])
        for i in range(4):
            for j in range(4):
                assert sum(N[i][t]*(P[j][t]-P[0][t]) for t in range(3))==2*((i==j)-(i==0))
        cert=Q(sum(sum(a*b for a,b in zip(n,d)) for n,d in zip(N,D)),200)
        assert cert>=Q(211,100)
        print("horizontal dual bound",rep,str(cert))

if __name__=="__main__":
    census()
    crossing()
