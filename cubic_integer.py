"""Independent, standard-library-only expansion of the cubic moment certificate.
Every polynomial is a dictionary on (t degree, beta degree, h degree).
Only signed integer arithmetic is used.  Run Python 3.9+ without -O.
"""
from math import comb
from collections import Counter
if not __debug__:raise RuntimeError("assertions required")

class Z(dict):
    def __add__(self,other):
        if isinstance(other,int):other=constant(other)
        q=Z(self)
        for k,x in other.items():q[k]=q.get(k,0)+x
        return Z((k,x) for k,x in q.items() if x)
    __radd__=__add__
    def __neg__(self):return Z((k,-x) for k,x in self.items())
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return (-self)+other
    def __mul__(self,other):
        if isinstance(other,int):
            return Z((k,x*other) for k,x in self.items() if x*other)
        d=Counter()
        for (i,j,k),a in self.items():
            for (u,v,w),b in other.items():d[i+u,j+v,k+w]+=a*b
        return Z((k,x) for k,x in d.items() if x)
    __rmul__=__mul__
    def __pow__(self,e):
        assert e>=0
        if not e:return constant(1)
        if e==1:return self
        a=self**(e//2)
        return a*a*self if e%2 else a*a
    def derivative(self):
        return Z(((i-1,j,k),i*v) for (i,j,k),v in self.items() if i)
    def shift(self):
        d=Counter()
        for (i,j,k),v in self.items():
            for a in range(i+1):d[a,j,k+i-a]+=comb(i,a)*v
        return Z((k,x) for k,x in d.items() if x)
    def div1mt(self):
        out=Z()
        # q_i - q_(i-1) = input_i
        for deg in range(max(i for i,j,k in self)):
            for j,k in set((j,k) for i,j,k in self):
                a=self.get((deg,j,k),0)+out.get((deg-1,j,k),0)
                if a:out[deg,j,k]=a
        assert self==out*(1-t)
        return out
    def beta_one(self):
        d=Counter()
        for (i,j,k),v in self.items():d[i,0,k]+=v
        return Z((k,x) for k,x in d.items() if x)
    def chart(self,axis,m):
        n=max(k[axis] for k in self)
        d=Counter()
        for key,val in self.items():
            a=key[axis]
            k=list(key)
            if m is None: # x = 1+u
                for u in range(a+1):
                    k[axis]=u
                    d[tuple(k)]+=val*comb(a,u)
            else: # x = u/(m(1+u)), multiply by (m(1+u))^n
                for u in range(a,n+1):
                    k[axis]=u
                    d[tuple(k)]+=val*m**(n-a)*comb(n-a,u-a)
        return Z((k,x) for k,x in d.items() if x)
def constant(n):return Z({(0,0,0):n}) if n else Z()
t=Z({(1,0,0):1})
b=Z({(0,1,0):1})
h=Z({(0,0,1):1})
W=1+b
V=W-b*t
B=V**3
R=t**2+t*V+V**2
P=1+V+V**2
N=P.derivative()*R-P*R.derivative()
M=(-B*N-R**2).div1mt()
J2=(N.derivative()*R-2*N*R.derivative())*W*R+2*M.derivative()*R-6*M*R.derivative()
K18=(-9*B*J2-2*(b*b+4*b+1)*R**4).div1mt()
A18=18*P*R**4*W**2+18*h*M*R**2*W+h*h*K18
S=R**5
D=S*S.shift()*W**2
numerator=18*((1-t)*P*W-h)*D-B*A18.shift()*S+t**3*A18*S.shift()
assert all(k>=2 for i,j,k in numerator)
E18=Z(((i,j,k-2),v) for (i,j,k),v in numerator.items())
assert h*h*E18==numerator
for sign in (-1,1):
    for unit in (False,True):
        q=(18*D+sign*E18).beta_one() if unit else 54*D+sign*10*E18
        # Reverse the order of the bounded chart operations from cubic.py.
        if not unit:q=q.chart(1,7)
        q=q.chart(2,16 if unit else 4)
        for interval in (1,None):
            ans=q.chart(0,interval)
            assert min(ans.values())>0 and ans.get((0,0,0),0)>0
            print('sign',sign,'unit',unit,'t<=1' if interval else 't>=1',
                  'positive coefficients',len(ans),'minimum',min(ans.values()))
print('Exact polynomial certificate passed.')
