"""Exact calibration of the count-only covariance inequality.

All nonempty subsets of admissible integer risk values up to N=13,
each with both possible terminal labels. No floating point operations.
"""
from fractions import Fraction as F
from itertools import combinations
from math import prod
from collections import Counter

def bound(n,a):
    if not (2<=a<=n):raise ValueError('N >= a >= 2')
    return F(2*n*(n+a-2),2*(n+a-2)+n*(n-a))

def kernel(Y):
    p=[F(1)]
    g=[F(0)]
    for y in Y:
        p.append(p[-1]*F(y-1,y))
        g.append(g[-1]+F(1,y*(y-1)))
    return p,g

def risk_ratio(y):
    return (prod(F(r,r-1)for r in y)-1)/sum(F(1,r*(r-1))for r in y)

def run(limit=13):
    if not __debug__:raise ValueError('assertions must be enabled')
    counts=Counter()
    for n in range(2,limit+1):
        global_min={}
        for a in range(2,n+1):
            known=bound(n,a)
            hits=[]
            for Y in combinations(range(n,1,-1),a-1):
                r=risk_ratio(Y)
                assert r>=known
                if r==known:hits.append(Y)
                p,g=kernel(Y)
                ratios=[(1-x)/(x*j) for x,j in zip(p[1:],g[1:])]
                assert all(known<=x<=n for x in ratios)
                assert ratios==sorted(ratios,reverse=True)
                assert ratios[-1]==r
                # The ratio for indicator kernels indexed by i<=j is the ith ratio.
                counts['nonzero_indicator_pairs']+=a*(a-1)//2
                counts['nonempty_risk_sets']+=1
                for last_c in (0,1):
                    d=a-last_c
                    global_min[d]=min(global_min.get(d,n),r)
                    counts['orders']+=1
                # A strictly ordered example. Kernel covariance is computed both by
                # a direct discrete sum and with weighted conditional contributions.
                mass=[x-y for x,y in zip(p,p[1:])]+[p[-1]]
                f=[F(i*i+1)for i in range(a)]
                h=[F(i*(i+1),2)for i in range(a)]
                def expect(v):return sum(x*y for x,y in zip(v,mass))
                cov=expect([x*y for x,y in zip(f,h)])-expect(f)*expect(h)
                def residual(v):
                    z=[F(0)]*a
                    for i in reversed(range(1,a)):
                        z[i-1]=z[i]+p[i]*(v[i]-v[i-1])
                    return z[:-1]
                uv=[x*y for x,y in zip(residual(f),residual(h))]
                v=sum(x*(s-t)for x,s,t in zip(uv,g[1:],g))
                bykernel=sum(x*(1/s-1/t)for x,s,t in zip(uv,p[1:],p))
                assert cov==bykernel and known*v<=cov<=n*v
                if a<n and a>=3:assert known*v<cov
                counts['strict_examples']+=1
            assert hits==[tuple(range(n,n-a+2,-1))+(2,)],(n,a,hits)
            counts['classes']+=1
        assert len(global_min)==n
        for d,v in global_min.items():
            assert v==bound(n,max(d,2))
            counts['count_pairs']+=1
    assert bound(6,4)==F(24,7)
    return dict(counts)

if __name__=='__main__':
    import json
    print(json.dumps(run(),sort_keys=True))
