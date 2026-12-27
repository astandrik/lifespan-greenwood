"""Finite-cohort cap bounds. Exact rational inputs and comparisons, no dependencies.

D: observed death. C: right censoring. Times may be zero. Failures win ties.
mu is an area through tau >= last failure. v is the SQUARED Greenwood SE.
Use a supported tau unless extension=True. All bounds are infima or suprema.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("leave Python assertions enabled")

ZERO=F(0)
ONE=F(1)

def rational(a):
    if type(a) not in (F,int,str):
        raise TypeError("supply integer, Fraction or decimal string, not binary float")
    return F(a)

def require(condition,message):
    if not condition:
        raise ValueError(message)

@dataclass(frozen=True)
class Cut:
    """The number a - sqrt(b)."""
    a:F
    b:F=ZERO
    def __post_init__(self):
        require(self.b>=0,"negative radical")
    def compare(self,t):
        z=self.a-t.a
        if z<0:
            return -t.compare(self)
        # sign of z + sqrt(t.b) - sqrt(self.b)
        w=self.b-t.b-z*z
        if w<0:
            return 1
        delta=4*z*z*t.b-w*w
        return int(delta>0)-int(delta<0)
    def __lt__(self,t):
        return self.compare(t)<0
    def bracket(self,digits=10):
        d=10**digits
        j=isqrt(self.b.numerator*d*d//self.b.denominator)
        exact=j*j*self.b.denominator==self.b.numerator*d*d
        return self.a-F(j+(not exact),d),self.a-F(j,d)

def check(n,c,mu,v,h):
    require(type(n)==type(c)==int and n>=1 and 0<=c<=n,"need N>=1 and 0<=c<=N")
    m,v,h=map(rational,(mu,v,h))
    require(m>=0 and v>=0 and h>0,"domain")
    return m,v,h

def words(n,c):
    for cc in combinations(range(n),c):
        w=['D']*n
        for j in cc:
            w[j]='C'
        yield ''.join(w)

def classes(n,c,mu,v):
    """n here denotes total cohort size N. Return feasible terminal classes r."""
    d=n-c
    if mu==0:
        return [int(c>0)] if not v else []
    ans=[]
    for r in [0,1]:
        if r>c or d+r==0:
            continue
        a=d+r
        vmax=mu*mu*F(a-1,a)
        if v<vmax or (v==vmax and (a==1 or c==r)):
            ans.append(r)
    return ans

def profile(w,extension=False):
    """Indices with distinct accumulated Greenwood weights, keeping the last gap."""
    n=len(w)
    require(n and all(x in 'DC' for x in w),'word')
    surv=ONE
    g=[]
    slots=[]
    strict=[]
    for i,ch in enumerate(w,1):
        if i>1 and w[i-2:i]=='CD':
            strict.append(len(g))
        if ch=='D' and i<n:
            slots.append((i-1,surv))
            g.append(F(1,(n-i)*(n-i+1)))
            surv*=F(n-i,n-i+1)
    slots.append((n if extension and w[-1]=='C' else n-1,surv))
    return slots,g,strict

def feasible_profile(g,strict,mu,v):
    cap=sum(g,ZERO)*mu*mu
    if v>cap:
        return False
    if not mu:
        return not strict
    if v==0 and any(i!=0 for i in strict):
        return False
    if v==cap and any(i!=len(g) for i in strict):
        return False
    return True

def pool(g,diff):
    """Decreasing weighted PAVA. Rows contain (weight, weighted slope, length)."""
    blocks=[]
    require(len(g)==len(diff),"one reward per weight is required")
    for a,b in zip(g,diff):
        assert a>0 and b>=0
        blocks.append((a,b,1))
        while len(blocks)>=2:
            x,y,j=blocks[-2]
            u,v,k=blocks[-1]
            if y*u>v*x:
                break
            blocks[-2:]=[(x+u,y+v,j+k)]
    return blocks

def evaluate(slots,g,mu,v,h,n,k):
    """Infimum for one word and one hinge k. Value divided by N."""
    b=[F(max(k-j,0))/p for j,p in slots]
    dif=[a-d for a,d in zip(b,b[1:])]
    return objective(pool(g,dif),mu,v,h,n,k,b[0])

def objective(blocks,mu,v,h,n,k,b0):
    """Use the reward at energy v. After saturation the omitted tail is free."""
    a=(n-k)*h+mu*b0
    q=sum((y*y/x for x,y,_ in blocks),ZERO)
    residual=v
    for x,y,_ in blocks:
        if not y:
            break
        if residual*y*y <= mu*mu*x*x*q:
            return Cut(a/n,residual*q/(n*n))
        residual-=x*mu*mu
        a-=y*mu
        q-=y*y/x
        assert residual>=0 and q>=0
    return Cut(a/n)

def run_cuts(slots,g,mu,v,h,n):
    """Yield each needed (cut, value) after pre-pooling consecutive deaths.

    For a cut at J_t, rewards after t vanish. Before t, a block in which
    J increases by one has constant slope, except possibly for a larger
    final slope. Its aggregate weight and reward are prefix differences.
    """
    prefix=[ZERO]
    for x in g:prefix.append(prefix[-1]+x)
    ends=[i for i in range(1,len(slots)) if slots[i][0]>slots[i-1][0]+1]
    cuts=[j for j,p in slots]
    if cuts[-1]!=n:cuts.append(n)
    for t,k in enumerate(cuts):
        last=min(t,len(g))
        weights=[]
        rewards=[]
        b0=previous=F(k-slots[0][0])/slots[0][1]
        start=0
        for end in ends+[len(g)]:
            if start==last:break
            stop=min(end,last)
            j,p=slots[stop]
            current=F(k-j)/p
            weights.append(prefix[stop]-prefix[start])
            rewards.append(previous-current)
            previous=current
            start=stop
        assert start==last
        yield k,objective(pool(weights,rewards),mu,v,h,n,k,b0)

def lower(n,c,mu,v,h,extension=False,limit=150000,subset=None):
    """Return value, minimizing word and hinge. subset restricts the word list."""
    mu,v,h=check(n,c,mu,v,h)
    require(classes(n,c,mu,v),"incompatible summaries")
    if subset is None:
        require(comb(n,c)<=limit,"word limit exceeded, use a proven reduction or change limit")
        subset=words(n,c)
    best=None
    for w in subset:
        require(len(w)==n and w.count('C')==c,"wrong word counts")
        slots,g,strict=profile(w,extension)
        if not feasible_profile(g,strict,mu,v):
            continue
        for k,val in run_cuts(slots,g,mu,v,h,n):
            if best is None or val<best[0]:
                best=(val,w,k)
    require(best is not None,"no feasible word in search")
    return best

def pack(total,cap,slots):
    """Sum of squares from filling equal slots left to right."""
    if total==0:
        return ZERO
    assert 0<total<=cap*slots
    m,remainder=divmod(total,cap)
    return m*cap*cap+remainder*remainder

def square_ceiling(a,r,m,h,b):
    """Largest sum of squares at clipped sum >= b on a-r smallest times."""
    total=a*m
    assert 0<=b<=(a-r)*min(m,h)
    if r:
        cap=min(h,total-b)
        return (total-b)**2+pack(b,cap,a-1)
    if b<=h:
        return total**2
    return (total-b+h)**2+pack(b-h,h,a-1)

def upper(n,c,mu,v,h,digits=11):
    """Bracket the sharp supremum. Each result (lo,hi,r) is in days per subject."""
    m,v,h=check(n,c,mu,v,h)
    feasible=classes(n,c,m,v)
    require(feasible,'incompatible summaries')
    rows=[]
    for r in feasible:
        a=n-c+r
        target=a*m*m+a*a*v
        lo=ZERO
        hi=(n-c)*min(m,h)
        if square_ceiling(a,r,m,h,hi)>=target:
            lo=hi
        else:
            while (hi-lo)*10**digits>n:
                mid=(lo+hi)/2
                if square_ceiling(a,r,m,h,mid)>=target:
                    lo=mid
                else:
                    hi=mid
        rows.append(((lo+c*h)/n,(hi+c*h)/n,r))
    return max(x[0]for x in rows),max(x[1]for x in rows),rows

def quick(n,c,mu,v,h):
    """Conservative two-moment envelope, with N times Greenwood variance."""
    m,v,h=check(n,c,mu,v,h)
    q=F(c,n)
    lo=Cut((m+h)/2-q*h,((h-m)**2+n*v)/4)
    return max(Cut(ZERO),lo),(1-q)*min(m,h)+q*h
