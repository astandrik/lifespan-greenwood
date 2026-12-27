"""Feasibility with no losses before H and stop at or beyond H.

Independent of the endpoint optimizer. Input z is the proposed TOTAL.
Single-root arithmetic suffices even when the proposed total is irrational.
The separate tests compare at a proposed infimum only after this calculation.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import total_ordering

def sign(x):return int(x>0)-int(x<0)

@total_ordering
@dataclass(frozen=True,eq=False)
class Root:
    """a + b sqrt(r), with rationals and a common nonnegative r."""
    a:F
    b:F=F(0)
    r:F=F(0)
    def __post_init__(self):
        for key in ('a','b','r'):
            x=getattr(self,key)
            if type(x) not in (F,str,int):raise TypeError(key)
            object.__setattr__(self,key,F(x))
        if self.r<0:raise ValueError("negative radical")
    def common(self,x):
        if not isinstance(x,Root):return Root(x,0,self.r)
        if x.r!=self.r:raise ValueError("different radicals")
        return x
    def __neg__(self):return Root(-self.a,-self.b,self.r)
    def __add__(self,x):
        x=self.common(x)
        return Root(self.a+x.a,self.b+x.b,self.r)
    __radd__=__add__
    def __sub__(self,x):return self+(-self.common(x))
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        x=self.common(x)
        return Root(self.a*x.a+self.b*x.b*self.r,self.a*x.b+self.b*x.a,self.r)
    __rmul__=__mul__
    def __truediv__(self,x):return self*F(1,x)
    def sq(self):return self*self
    def sgn(self):
        if not self.b or not self.r:return sign(self.a)
        if not self.a or sign(self.a)==sign(self.b):return sign(self.b)
        return sign(self.a)*sign(self.a*self.a-self.b*self.b*self.r)
    def __eq__(self,x):
        if not isinstance(x,(Root,int,F)):return NotImplemented
        return (self-x).sgn()==0
    def __lt__(self,x):return (self-x).sgn()<0

def compatible_through(n,c,ml,mh,vl,vh,h,z,only=None):
    """Return one possible prefix size or None. Only for 1 <= c <= N.

    The j designated deaths may occur at H. Such a tie can be split before
    the remaining events, since all deaths precede censorings.
    """
    if not (type(n)==type(c)==int and 1<=c<=n):raise ValueError("counts")
    if not all(type(t)in(int,F,str)for t in (ml,mh,vl,vh,h)):raise TypeError("rational inputs")
    ml,mh,vl,vh,h=map(F,(ml,mh,vl,vh,h))
    if not(0<=ml<=mh and 0<=vl<=vh and h>0):raise ValueError("bad box or horizon")
    if not isinstance(z,Root):z=Root(z)
    if z<c*h or z>n*h or z>n*mh:return None
    a=z/n
    mstart=max(z.common(ml),a)
    # This is the maximum number of subjects charged H.
    q=0
    while q<n and z>=(q+1)*h:q+=1
    remainder=z-q*h
    for k in range(c,q+1):
        j=n-k
        if only is not None and j!=only:continue
        s=z-k*h
        if j:
            bmin=(j*mstart-s).sq()/(n*j*k)
            bmax=(j*mh-s).sq()/(n*j*k)
            spread=((q-k)*h*h+remainder.sq()-s.sq()/j)/(n*n)
        else:
            bmin=bmax=spread=z.common(0)
        if bmin>vh:continue
        peak=bmax+spread+(mh-a).sq()*F(k-c,k-c+1)
        open_top=c>1 and k>c and mh>a
        if peak>vl or (peak==vl and not open_top):return j
    return None

def exact_floor(x):
    """Floor of a rational plus a signed square root using integer division."""
    from math import isqrt,lcm
    p,q=x.r.numerator,x.r.denominator
    coef=x.b/q
    den=lcm(x.a.denominator,coef.denominator)
    a,b=int(den*x.a),int(den*coef)
    sq=b*b*p*q
    t=isqrt(sq)
    if b<0:t=-t-int(t*t!=sq)
    return (a+t)//den

def divide(x,y):
    """Same real quadratic field. The divisor is strictly positive."""
    assert y>0 and x.r==y.r
    norm=y.a*y.a-y.b*y.b*y.r
    if not norm:return x/(2*y.a)
    return x*Root(y.a,-y.b,y.r)/norm

def reduced(n,c,ml,mh,vl,vh,h,z):
    """Equivalent constant-size test. Return a valid prefix size or None."""
    if not(type(n)==type(c)==int and 1<=c<=n):raise ValueError("counts")
    if not all(type(t)in(int,F,str)for t in (ml,mh,vl,vh,h)):raise TypeError("rational inputs")
    ml,mh,vl,vh,h=map(F,(ml,mh,vl,vh,h))
    if not(0<=ml<=mh and 0<=vl<=vh and h>0):raise ValueError("bad box or horizon")
    if not isinstance(z,Root):z=Root(z)
    if z<c*h or z>n*h or z>n*mh:return None
    b=z/n
    a=max(z.common(ml),b)
    x=a-b
    y=h-b
    q=exact_floor(z/h)
    assert c<=q<=n
    def floor_level(k):
        if k==n:return z.common(0)
        return ((n-k)*x+k*y).sq()/(n*k*(n-k))
    w=mh-b
    C=(q*h*h+(z-q*h).sq()-n*b.sq())/(n*n)
    peak=C+2*w*y/n+(1-F(1,n)-F(c-1,q*(q-c+1)))*w.sq()
    if peak<vl or (peak==vl and q>c>1 and w>0):return None
    if floor_level(q)<=vh:return n-q
    # If q misses the lower test, the common overlap lies above vh. Thus
    # the lower-minimizing interval contains a witness whenever possible.
    if y==0:return None
    k0=min(q,max(c,exact_floor(divide(n*x,x+y))))
    for k in (k0,min(k0+1,q)):
        if floor_level(k)<=vh:return n-k
    return None
