"""Check the scalar bounds used to force every horizontal coordinate to an endpoint."""
from fractions import Fraction as Q
from enclosures import box, SCALE

root3=box(3).sqrt()
C=2/root3
e=Q(1,10)
h=Q(3,50)
D=C*e*e
assert (root3*h+(C*(2*h+D)).sqrt()).hi < box(Q("0.4937")).lo < box(Q(1,2)).lo
b=(C*(2+D/h)/h).sqrt()
s=(1-(2*C*e)*(2*C*e)).sqrt()/(1+2*root3*D)
assert s.lo > box(Q("0.9355")).hi
direction=(s-(2*(1-s*s)).sqrt())/3
beta=(2*D).sqrt()
lam=(beta+(beta*beta+4/root3).sqrt())/2
error=beta*(lam+beta*e*b)
for name,val in [('b/h',b),('horizontal component',direction),('sqrt(lambda)',lam),
                 ('beta',beta),('gradient error',error)]:
    print(name,'scaled integer enclosure',val.lo,val.hi,'denominator',SCALE)
assert b.hi<box(Q(13,2)).lo and beta.hi<box(Q("0.152")).lo
assert direction.lo>box(Q("0.145")).hi and lam.hi<box(Q("0.840")).lo
assert error.hi<box(Q("0.143")).lo

# New right-hand expansion of the globally maximal simplex at its first transition.
L=box(Q("1.72107697"),Q("1.72107699"))
x=1/(L*L)
k=Q(1,6)
d=Q(1,2)-k
a=(3*k*k+d*d*x).sqrt()
b=(3+x).sqrt()
c=(3*k*k-k+Q(3,4)+d*d*x).sqrt()
u=3*k-d*x
v=3*k-Q(1,2)-d*x
f=a+d*b/2+3*c/2
fkk=(3+x)/a-u*u/(a*a*a)+Q(3,2)*((3+x)/c-v*v/(c*c*c))
fkx=-d/a-u*d*d/(2*a*a*a)-1/(4*b)+Q(3,2)*(-d/c-v*d*d/(2*c*c*c))
fkl=-2*fkx/(L*L*L)
speed=18*fkl/fkk
gain=fkl*fkl/(2*fkk*f*f)
for name,value in [('normalized vertex speed',speed),('quadratic radius gain',gain)]:
    print(name, 'scaled integer enclosure',value.lo,value.hi,'denominator',SCALE)

# Signs for the five distinct optimally lifted projections near the second crossing.
L=box(Q(17,4),Q(9,2))
k=box(Q(8,100),Q(95,1000))
t=(Q(1,2)-k)/L
corners=[(-1,-1,-1),(-1,1,1),(1,-1,1),(1,1,-1),(1,1,1)]
weights=[Q(-1,2)]+[Q(1,2)]*3
grad=[[Q(q[j],4)-w*k for j in range(3)]+[w*t] for q,w in zip(corners,weights)]
grad.append([k,k,k,-t])
length=[sum(v*v for v in a).sqrt() for a in grad]
matrix=[[sum(a[i]*a[j]/l for a,l in zip(grad,length)) for j in range(4)] for i in range(3)]
smallest=min((q[j]*sum(matrix[j][z]*a[z] for z in range(4))).lo
             for q,a in zip(corners,grad) for j in range(3))
print('distinct family, horizontal inward derivative lower bound:',smallest,'denominator',SCALE)
assert smallest>box(Q(1,100)).hi
