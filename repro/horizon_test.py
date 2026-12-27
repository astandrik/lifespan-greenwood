"""Independent test for the sharp ceiling of Q using a cut simplex.

Normalize m=1. For each word, coordinates are the area increments between
successive main dates. Sum = 1. Reaching H is a single half-space condition.
The maximum variance of this convex quadratic is at an original vertex
or an edge cut by the half-space. Test actual strict gaps on those vertices.
"""
import itertools
import json
from collections import Counter
from fractions import Fraction as F
from followup import ceiling,fixed

def envelope(w,h):
    n=len(w)
    b=w.index('C')   # number of deaths before the first loss
    terminal=(b==w.count('D'))
    first_loss_can_equal_bound=terminal
    inverse=F(1)
    g=[F(0)]
    force=set()
    q=[]
    for pos,letter in enumerate(w):
        if letter!='D':continue
        if pos and w[pos-1]=='C':force.add(len(g)-1)
        if pos==n-1:continue
        q.append(inverse if len(g)-1<=b else F(0))
        y=n-pos
        g.append(g[-1]+F(1,y*(y-1)))
        inverse*=F(y,y-1)
    q.append(inverse if len(g)-1<=b else F(0))
    assert len(q)==len(g) and q[b]==max(q)
    # No constraint other than x_(b+1) > H (or tau >= H in the all-D-first
    # word) prevents placing the first loss after observation up to H.
    if h>max(q) or (h==max(q) and not terminal):return None
    def actual(y):
        return force<=set(y) and (first_loss_can_equal_bound or sum(q[i]*t for i,t in y.items())>h)
    # The only original vertices are unit vectors. For a mixture of i<j
    # with mass r at j, energy is G_i + r^2 (G_j-G_i).
    candidates=[(g[i],actual({i:F(1)})) for i,x in enumerate(q) if x>=h]
    for i,j in itertools.combinations(range(len(q)),2):
        if not min(q[i],q[j])<h<max(q[i],q[j]):continue
        weight=(h-q[i])/(q[j]-q[i])
        candidates.append((g[i]+weight*weight*(g[j]-g[i]),actual({i:1-weight,j:weight})))
    upper,uc=max(candidates)
    if h<=1:lower,lc=F(0),actual({0:F(1)})
    else:
        # Cauchy on the pre-loss risks. The minimum uses constant tails
        # for these risks and zero for all subsequent risks.
        r=(h-1)/(q[b]-1)
        assert q[b]-1==n*g[b] and 0<r<=1
        y={b:r}
        if r<1:y[0]=1-r
        lower,lc=g[b]*r*r,actual(y)
    assert lower<upper or (lower==upper and lc and uc)
    return lower,lc,upper,uc

def intersects(band,l,u):
    low,lc,high,hc=band
    return (low<u or (low==u and lc)) and (high>l or (high==l and hc))

def run(max_n=8):
    counts=Counter()
    for n in range(2,max_n+1):
        for c in range(1,n):
            words=[''.join('C'if i in lost else 'D' for i in range(n))
                   for lost in itertools.combinations(range(n),c)]
            critical=F(n-c,n*c)
            global_top=F(n-c,n-c+1)
            tests={F(1,8),F(1,3),F(2,3),F(1),F(7,6),F(3,2),F(2),F(3),F(n,c),F(n)}
            for h in tests:
                sections=[envelope(w,h) for w in words]
                sections=[s for s in sections if s is not None]
                counts['word_horizon_cases']+=len(words)
                ends={F(0),F(1),critical,global_top}
                for low,lc,high,uc in sections:ends.update((low,high))
                edges=sorted(ends)
                cases={(x,x)for x in edges}
                for a,b in zip(edges,edges[1:]):
                    cases.add((a,b));cases.add(((a+b)/2,(a+b)/2))
                for lo,up in cases:
                    ref=any(intersects(S,lo,up)for S in sections)
                    try:out=ceiling(n,c,F(1,4),F(1),lo,up)
                    except ValueError:
                        assert not ref and (lo>global_top or (c>1 and lo==global_top))
                        counts['rejected']+=1
                        continue
                    assert out.permits(h)==ref,(n,c,h,lo,up,out,ref)
                    counts['point' if lo==up else 'variance_interval']+=1
                    if out.value==h:counts['closed_contact' if out.closed else 'open_contact']+=1
    assert fixed(3,2,1,'1/6').value==F(3,2)
    jump=fixed(3,2,1,'2/9')
    assert jump.value==F(1,3) and not jump.permits(F(1,3))
    assert jump.permits(F(1,3)-F(1,10**20))
    assert ceiling(3,2,0,1,'1/8','1/4').value==F(3,2)
    assert fixed(2,1,0,0).value==0
    return dict(counts)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    print(json.dumps(run(),sort_keys=True))
