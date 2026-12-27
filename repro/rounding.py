"""Exact endpoints for independent closed intervals for m and v=s^2.

If the lower corner of a particular order has irrational mean, its value
is either rational or a bare positive square root. All comparisons below
are exact. A word is tested for activity before passing to the closure.
"""
from dataclasses import dataclass
from math import comb
from fractions import Fraction as F
from greenwood import (check,require,Cut,profile,words,feasible_profile,run_cuts,ZERO)
from endpoints import upper_exact,complete_sum,times

@dataclass(frozen=True)
class Value:
    a:F
    b:F=ZERO
    positive_root:bool=False
    def __post_init__(self):
        assert self.a>=0 and self.b>=0
        assert self.a==0 if self.positive_root else self.a**2>=self.b
    def compare(self,other):
        if self.positive_root and other.positive_root:
            return int(self.b>other.b)-int(self.b<other.b)
        if not self.positive_root and not other.positive_root:
            return Cut(self.a,self.b).compare(Cut(other.a,other.b))
        if self.positive_root:
            return -other.compare(self)
        # compare a with sqrt(b)+sqrt(other.b), after checking the sign
        t=self.a**2-self.b-other.b
        if t<0:return -1
        return int(t*t>4*self.b*other.b)-int(t*t<4*self.b*other.b)
    def __lt__(self,other):return self.compare(other)<0
    def bracket(self,digits=12):
        if not self.positive_root:return Cut(self.a,self.b).bracket(digits)
        l,u=Cut(ZERO,self.b).bracket(digits)
        return -u,-l

def val(x):return Value(x.a,x.b)

@dataclass(frozen=True)
class Box:
    left:Value
    right:Value
    left_closed:bool
    right_closed:bool
    limiting_word:str
    mean_sq:F
    variance:F

def active(g,strict,mhi,vl,vh):
    cap=sum(g,ZERO)*mhi*mhi
    if vl>cap:return False
    if cap==0 or vh==0 or vl==cap:return feasible_profile(g,strict,mhi,vl)
    return True

def identify_box(n,c,ml,mh,vl,vh,h,extension=False,limit=150000):
    ml,vl,h=check(n,c,ml,vl,h)
    mh,vh,_=check(n,c,mh,vh,h)
    require(ml<=mh and vl<=vh,"reversed reporting interval")
    require(comb(n,c)<=limit,"word limit")
    u,uc,_=upper_exact(n,c,mh,vl,h)
    best=None
    for w in words(n,c):
        slots,g,strict=profile(w,extension)
        if not active(g,strict,mh,vl,vh):continue
        cap=sum(g,ZERO)
        sq=max(ml*ml,vl/cap if cap else ZERO)
        vv=min(vh,cap*sq)
        if sq>ml**2:
            # At the peak all area is in the final slot. At most one exit
            # contributes. Extension with a final C removes even that exit.
            j,p=slots[-1]
            l=Value(ZERO,min(h*h,sq/(p*p))*F(n-j,n)**2,True)
        else:
            l=val(min(y for k,y in run_cuts(slots,g,ml,vv,h,n)))
        if best is None or l<best[0]:
            best=l,w,sq,vv
    assert best is not None
    l,w,sq,vv=best
    lc=(c==0)
    if c==1:
        # A lower endpoint needs the complete N-point extremum.
        g0=F(n-1,n)
        ms=max(ml**2,vl/g0 if g0 else ZERO)
        vs=min(vh,ms*g0)
        if ms>ml**2:
            full=Value(ZERO,min(ms,h*h/(n*n)),True)
            tall=h*h<=ms*n*n
        else:
            full=val(times(complete_sum(n,ml,vs,h),F(1,n)))
            tall=h<=ml or (h-ml)**2<=n*(n-1)*vs
        lc=l.compare(full)==0 and tall
    assert l<val(u) or (l.compare(val(u))==0 and lc and uc)
    return Box(l,val(u),lc,uc,w,sq,vv)

if __name__=='__main__':
    print(identify_box(3,1,1,'11/10','1/8','1/4',4))
