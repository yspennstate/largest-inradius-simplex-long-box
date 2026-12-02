"""Exact global localization and support certificates up to the first transition."""
from functools import cache, reduce
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, perm, prod
from enclosures import box

@cache
def determinant(m):
    if not m:
        return 1
    return sum((-1)**i*x*determinant(tuple(row[:i]+row[i+1:] for row in m[1:]))
               for i,x in enumerate(m[0]))

p=[(-1,)*4]+[tuple(1-2*(i==j) for j in range(4)) for i in range(4)]
n=[(-1,)*4]+[tuple(1-3*(i==j) for j in range(4)) for i in range(4)]
coords=list(product(range(5),range(4)))
subsets=[s for k in range(1,5) for s in combinations(range(4),k)]
T=Q(77,50)

def census():
    corners=list(product((-1,1),repeat=4))
    maxsets={frozenset(tuple(a*b for a,b in zip(v,s)) for v in p) for s in corners}
    hist={}
    for vertices in combinations(corners,5):
        d=abs(determinant(tuple(tuple(x-y for x,y in zip(v,vertices[0])) for v in vertices[1:])))
        hist[d]=hist.get(d,0)+1
        assert (d==48)==(frozenset(vertices) in maxsets)
    assert hist=={0:1360,16:2672,32:320,48:16}
    print("corner determinant histogram:",sorted(hist.items()))

def matrices():
    # A six-vector represents sum (u+v*x)/sqrt(U) for the three length classes.
    b,c={},{}
    for a in coords:
        i,_=a
        for t in coords:
            j,m=t
            sign=-p[j][m]
            b[a,t]=n[i][m]*sign
            row=[0]*6
            for l,v in enumerate(n):
                block=0 if l==0 else (4 if l==4 else 2)
                factor=sign*v[m]
                row[block]+=sum(n[i][z]*v[z] for z in range(3))*factor
                row[block+1]+=n[i][3]*v[3]*factor
            c[a,t]=row
    return b,c

def canonical_form(row):
    g=reduce(gcd,row,0)
    return tuple(x//g for x in row) if g else tuple(row)

def coefficient_tables():
    b,c=matrices()
    special=canonical_form([-v for v in c[(0,3),(0,3)]])
    assert [a for a in coords if canonical_form([-v for v in c[a,a]])==special]==[(0,3)]
    forms,determinants=set(),set()
    # Index 4 is the unused part of T on the solid simplex.
    counts=[[labels.count(i) for i in range(4)]
            for labels in combinations_with_replacement(range(5),4)]
    for rows in permutations(range(5),4):
        ds,js={},[]
        for s in subsets:
            J=[(rows[j],j) for j in s]
            m=tuple(tuple(b[a,t] for t in J) for a in J)
            ds[s]=determinant(m)
            v=[0]*6
            for i,a in enumerate(J):
                for j,t in enumerate(J):
                    minor=tuple(row[:j]+row[j+1:] for u,row in enumerate(m) if u!=i)
                    factor=(-1)**(i+j)*determinant(minor)
                    for l in range(6):
                        v[l]-=factor*c[a,t][l]
            # Coefficient of J minus one thousandth of its linear part.
            k=len(s)
            factor=(999 if k==1 else 1000)*77**k*300**(4-k)*(24//perm(4,k))
            js.append(tuple(factor*x for x in v))
        determinants.add(min(tuple(ds[tuple(sorted(sigma[j] for j in s))] for s in subsets)
                             for sigma in permutations(range(4))))
        for alpha in counts:
            row=[0]*6
            for s,v in zip(subsets,js):
                mult=prod(alpha[j] for j in s)
                for j in range(6):
                    row[j]+=mult*v[j]
            forms.add(canonical_form(row))
    forms.remove((0,)*6)
    forms.remove(special)  # Its exact sign is the defining inequality for L*.
    return sorted(forms),sorted(determinants)

def support_check(forms,lo,hi):
    x=box(lo,hi)
    inv=[1/(3+x).sqrt(),1/(6+x).sqrt(),1/(3+4*x).sqrt()]
    failures=[v for v in forms if sum((v[2*i]+v[2*i+1]*x)*inv[i] for i in range(3)).lo<=0]
    if not failures:
        return 1
    assert hi-lo>Q(1,10**8)
    mid=(lo+hi)/2
    return support_check(failures,lo,mid)+support_check(failures,mid,hi)

def det_check(tables):
    degree=32
    den=perm(degree,4)*300**4
    coef=[[77**len(s)*300**(4-len(s))*(perm(degree,4)//perm(degree,len(s)))*c
           for s,c in zip(subsets,row)] for row in tables]
    greatest=-2*den
    for i in range(degree+1):
        for j in range(degree-i+1):
            for k in range(degree-i-j+1):
                alpha=(i,j,k,degree-i-j-k)
                mult=[prod(alpha[j] for j in s) for s in subsets]
                greatest=max(greatest,max(sum(u*v for u,v in zip(row,mult)) for row in coef))
    upper=48*(1+Q(greatest,den))
    assert upper<Q(3897,100)
    print("maximum degree-32 determinant coefficient:",str(upper),float(upper))

def localization():
    outer=Q("1.72108")
    root5=box(5).sqrt()
    for L in [Q(1),outer]:
        x=box(1/L**2)
        r=6/((3+x).sqrt()+3*(6+x).sqrt()+(3+4*x).sqrt())
        assert (400*root5*r*r*r*r/L).lo>box(Q(3898,100)).hi
    print("normalized determinant required: >38.98; barrier displacement:",str(T))
    forms,tables=coefficient_tables()
    print("120 matchings; determinant tables:",len(tables),"other support forms:",len(forms))
    det_check(tables)
    print("interval slabs for strict support forms:",support_check(forms,1/outer**2,Q(1)))

if __name__=="__main__":
    census()
    localization()
