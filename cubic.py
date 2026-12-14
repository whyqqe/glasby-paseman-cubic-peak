"""Exact certificate for the cubed binomial moment. Python + SymPy."""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from collections import defaultdict
if not __debug__:raise RuntimeError('assertions required')
rg,t,b,h=ring('t,b,h',QQ)
V=1+b-b*t
B=V**3
R=t*t+t*V+V*V
P=1+V+V*V
W=1+b
def diff(x):return x.diff(t)
def div(x,y):
    z,r=x.div(y)
    assert not r
    return z
N=diff(P)*R-P*diff(R)
M=div(-B*N-R**2,1-t)
J=(diff(N)*R-2*N*diff(R))*W*R/2+diff(M)*R-3*M*diff(R)
atone=(-B*J).compose(t,rg.one)/81
print("H(1)*W",atone,flush=True)
K=div(-B*J-atone*R**4,1-t)
A=P*R**4*W**2+h*M*R**2*W+h*h*K
def shift(x):return x.compose(t,t+h)
S=R**5
D=S*shift(S)*W**2
E=div(((1-t)*P*W-h)*D-B*shift(A)*S+t**3*A*shift(S),h*h)
print("Degrees",E.degrees(),len(E),D.degrees(),len(D),flush=True)
def transform(P,i,m=None):
    n=int(P.degree([t,b,h][i]))
    c=defaultdict(int)
    for key,value in P.items():
        exp=key[i]
        val=int(value*18)
        assert value*18==val
        if m is None:
            inds=range(exp+1)
            vec=[comb(exp,j) for j in inds]
        else:
            inds=range(exp,n+1)
            vec=[comb(n-exp,j-exp)*m**(n-exp) for j in inds]
        for j,v in zip(inds,vec):
            a=list(key)
            a[i]=j
            c[tuple(a)]+=val*v
    return rg.from_dict(dict(c))
def check(poly,lo,hh):
    poly=transform(transform(poly,2,hh),1,lo)
    for m in [1,None]:
        a=transform(poly,0,m)
        vals=[(k,v) for k,v in a.items() if v<0]
        print('side',m,len(a),'negative',len(vals),[k for k,v in vals[:4]],flush=True)
        assert not vals and a[(0,0,0)]>0
for sign in [1,-1]:check(3*D+sign*10*E,7,4)
for sign in [1,-1]:check((D+sign*E).compose(b,rg.one),1,16)

# The short range for weights > 1.
for a in range(7,64):
    for r in range(2,4*(a+1)):
        assert (3*r*r-3*r+1) % (a**3)
print('No cubic residue in the small-weight short range.')
# At unit weight the remaining rational inequality for r >= 100.
z=t+100
poly=(8*z**6+(2*z-1)**3*(8*z**3-(z-1)**3))*(z*z+z-2)-64*z**8
assert len(poly)==8 and all(v>0 for v in poly.values())
print('Unit weight polynomial:',poly)
def prefix(m,r):
    return sum(comb(m,j)**3 for j in range(r+1))
checks=0
for r in range(2,100):
    a0=prefix(r-1,r-1)
    a1=prefix(r,r)
    for m in range(r,3*r-1):
        assert prefix(m,r-1)*a1!=prefix(m,r)*a0
        checks+=1
print('Exact short unit-weight comparisons:',checks)
