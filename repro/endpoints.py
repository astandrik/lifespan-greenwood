"""Exact comparison of endpoints in the common-entry model. No external packages.

N,c are integers. m is the Kaplan--Meier area and v the uncorrected squared
Greenwood SE of that same area. H is the target cap, independent of the stop.
Interior probabilities/ages are not used as inputs. See the paper for assumptions.
"""
from fractions import Fraction as F
from dataclasses import dataclass
from greenwood import Cut, check, require, classes, square_ceiling, lower, ZERO

@dataclass(frozen=True)
class Interval:
    left: Cut
    right: Cut
    left_closed: bool
    right_closed: bool
    word: str
    cut: int
    upper_classes: tuple

def pp(x):
    return max(x, Cut(ZERO))

def times(x, d):
    assert d >= 0
    return Cut(x.a*d,x.b*d*d)

def complete_sum(n,m,v,h):
    """Sharp lower total for n fully observed times, using Greenwood units."""
    return min(Cut(k*h+t.a,t.b)
               for k in range(n+1)
               for t in [pp(Cut((n-k)*m,n*(n-k)*k*v))])

def upper_class(n,c,m,v,h,r):
    """A sharp upper TOTAL of the d failures and its inclusion flag."""
    a=n-c+r
    M=a*m
    Q=a*m*m+a*a*v
    top=(n-c)*min(m,h)
    qmax=square_ceiling(a,r,m,h,top)
    if qmax>=Q:
        b=Cut(top)
    else:
        # On each segment F(b) = A b^2+B b+C with A>0 and F nonincreasing.
        # Find the largest feasible cut. All breakpoints and tests are rational.
        u,w=ZERO,top
        def refine(x):
            nonlocal u,w
            if x<=u:return True
            if x>=w:return False
            if square_ceiling(a,r,m,h,x)>=Q:
                u=x
                return True
            w=x
            return False
        # Search each increasing family implicitly. Once a whole family has
        # been processed it has no knot strictly inside the current bracket.
        if r:refine(M-h)
        for family in range(1+r):
            lo,hi=0,a+1
            while hi>lo+1:
                i=(lo+hi)//2
                if refine(i*h if family==0 else M-M/i):lo=i
                else:hi=i
        mid=(u+w)/2
        def f(x):return square_ceiling(a,r,m,h,x)-Q
        B0,B1,B2=f(u),f(mid),f(w)
        assert B0>=0>B2
        A=2*(B2+B0-2*B1)/(w-u)**2
        B=(B2-B0)/(w-u)-A*(u+w)
        C=B0-A*u*u-B*u
        assert A>0 and 2*A*w+B<=0 and B*B>=4*A*C
        b=Cut(-B/(2*A),(B*B-4*A*C)/(4*A*A))
        assert Cut(u).compare(b)<=0 and b<Cut(w)
    # At the ceiling the decreasing pack is unique. Early censors require
    # a positive first date. At slack one can mix with the constant.
    if c==r or qmax>Q or a==1 or m==0:
        attained=True
    else:
        threshold=(a-1)*h if r==0 else min((a-2)*h,F(a-2,a-1)*M)
        attained=Cut(threshold)<b
    return b,attained

def upper_exact(n,c,mu,v,h):
    m,v,h=check(n,c,mu,v,h)
    feasible=classes(n,c,m,v)
    require(feasible,'incompatible summaries')
    values={r:upper_class(n,c,m,v,h,r) for r in feasible}
    b=max(x[0] for x in values.values())
    winners=tuple(r for r,z in values.items() if not b.compare(z[0]))
    return Cut((b.a+c*h)/n,b.b/(n*n)),any(values[r][1] for r in winners),winners

def lower_included(n,c,m,v,h,l):
    if not c:return True
    if c!=1 or not m:return False
    if h>m and (h-m)**2>n*(n-1)*v:return False
    return times(l,n).compare(complete_sum(n,m,v,h))==0

def identify(n,c,mu,v,h,extension=False,limit=150000):
    """Exact interval for a fixed summary, free supported stop by default."""
    m,v,h=check(n,c,mu,v,h)
    l,w,k=lower(n,c,m,v,h,extension,limit)
    u,uc,r=upper_exact(n,c,m,v,h)
    lc=lower_included(n,c,m,v,h,l)
    assert l<u or (l.compare(u)==0 and lc and uc)
    return Interval(l,u,lc,uc,w,k,r)

def regular_box(n,c,mlo,mhi,slo,shi,h,extension=False,limit=150000):
    """Exact infimum/supremum for regular independent rounding intervals.

    lo, hi are endpoints for printed area and SE, not its square.
    Returns extremal corners and results; flags for exact inputs do not imply
    inclusion of an endpoint of an open rounding interval.
    """
    ml,sl,h=check(n,c,mlo,slo,h)
    mh,sh,_=check(n,c,mhi,shi,h)
    require(ml<=mh and 0<sl<=sh and n-c>=2 and sh**2<=ml**2*(F(1,c+1)-F(1,n)),
            "requires a regular box")
    a=identify(n,c,ml,sh**2,h,extension,limit)
    b,flag,win=upper_exact(n,c,mh,sl**2,h)
    return a,b,flag,win
