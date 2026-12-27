"""Independent small-problem checks of sharp bounds, with no external packages.

The upper feasibility oracle uses vertices of linear constraint systems, not
the two extremal order types or the greedy packing formula. The lower oracle
uses exhaustive faces in death-date coordinates instead of the pooling rule.
The lower inclusion oracle checks residual moments after a cut.
"""
import itertools as it
from math import comb
from fractions import Fraction as F
from functools import lru_cache
from greenwood import Cut
from endpoints import identify, upper_exact, complete_sum
from collections import Counter

def signs(a,b): return a.compare(Cut(F(b)))
def scale(x,k): return Cut(x.a*k,x.b*k*k)
def nonnegative(x):return x if signs(x,0)>0 else Cut(F(0))

@lru_cache(None)
def histories(n,c):
    d=n-c
    result=[]
    # c_i censored subjects occur immediately after the i-th recorded death
    for gaps in it.combinations_with_replacement(range(d+1),c):
        count=Counter(gaps)
        strand='C'*count[0]+''.join('D'+'C'*count[j] for j in range(1,d+1))
        tail=bool(count[d])
        a=d+int(tail)
        risk=[n-i-sum(count[j] for j in range(i+1)) for i in range(a-1)]
        G=tuple(F(1,r*(r-1)) for r in risk)
        survival=[F(1)]
        for r in risk:survival.append(survival[-1]*F(r-1,r))
        # Date_i = 1 + h_i . z for m=1. Scale only when taking other m.
        coords=[]
        for i in range(a):
            row=[F(0)]*(a-1)
            for t in range(i+1):
                if t:row[t-1]+=1/survival[t]
                if t<a-1:row[t]-=1/survival[t]
            coords.append(tuple(row))
        strict=tuple(j for j in range(d) if count[j])
        result.append((strand,a,G,tuple(coords),strict))
    assert len(result)==comb(n,c)
    return tuple(result)

def allowed(g,strict,v): # m=1
    peak=sum(g,F(0))
    return v<=peak and (v or not any(j>0 for j in strict)) and (v!=peak or not any(j<len(g) for j in strict))

def solve(mat):
    """Gauss-Jordan with exact arithmetic, dropping non-vertices."""
    A=[list(a)+[b] for a,b in mat]
    k=len(A)
    for i in range(k):
        j=next((u for u in range(i,k) if A[u][i]),None)
        if j is None:return None
        A[i],A[j]=A[j],A[i]
        y=F(A[i][i])
        A[i]=[v/y for v in A[i]]
        for j in range(k):
            if j!=i and A[j][i]:
                t=A[j][i]
                A[j]=[a-t*b for a,b in zip(A[j],A[i])]
    return tuple(row[-1] for row in A)

def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))

def vertex_oracle(n,c,h,b):
    """Return max v (in closure) at death score >= b, m=1, and a strictness flag."""
    d=n-c
    assert 0<=b<=d*min(F(1),h)
    top=None
    open_ok=False
    for w,a,g,coords,strict in histories(n,c):
        l=a-1
        opts=[]
        if l:
            opts.append(((F(-1),)+(F(0),)*(l-1),F(-1)))
            opts.extend((tuple(F((i==j)-(i+1==j)) for j in range(l)),F(0))for i in range(l))
        for k in range(1,d+1):
            row=tuple(sum(v[j]for v in coords[:k])for j in range(l))
            if any(row):opts.append((row,b-k-(d-k)*h))
        for basis in it.combinations(opts,l):
            v=solve(basis)
            if v is None: continue
            if not all(dot(row,v)>=bound for row,bound in opts):continue
            q=sum((x*y*y for x,y in zip(g,v)),F(0))
            seq=(F(1),)+v+(F(0),)
            ok=all(seq[t]>seq[t+1]for t in strict)
            if top is None or q>top: top=q;open_ok=ok
            elif q==top and ok:open_ok=True
    assert top is not None
    return top,open_ok

@lru_cache(None)
def partitions(l):
    if not l:return ((),)
    return tuple(((0,i),)+tuple((a+i,b+i)for a,b in rest)
                 for i in range(1,l+1)for rest in partitions(l-i))

def support_all_faces(g,diff,v):
    """Exhaust every binding prefix at one and every contiguous partition."""
    best=None
    for k in range(len(g)+1):
        residual=v-sum(g[:k],F(0))
        if residual<0:break
        if residual>sum(g[k:],F(0)):continue
        fixed=sum(diff[:k],F(0))
        for part in partitions(len(g)-k):
            co=[(sum(diff[i+k:j+k]),sum(g[i+k:j+k]))for i,j in part]
            norm=sum((a*a/b for a,b in co),F(0))
            if norm and residual:
                ratio=[a/b for a,b in co]
                if any(u<t for u,t in zip(ratio,ratio[1:])):continue
                if residual*ratio[0]**2>norm:continue
            # With zero residual or remaining reward the boundary is constant.
            cost=Cut(-fixed,residual*norm)
            if best is None or cost<best:best=cost
    assert best is not None
    return best

def face_lower(n,c,h,v,extension):
    d=n-c
    best=None
    for w,a,g,coords,strict in histories(n,c):
        if not allowed(g,strict,v):continue
        # Place each C at the previous D for the infimum, except a supported terminal C.
        cnt=Counter()
        j=0
        for ii,x in enumerate(w):
            if x=='D':j+=1
            if not extension and ii==n-1 and x=='C':cnt[a]+=1
            else:cnt[j]+=1
        # cnt[0] is at 0. Enumerate whole blocks of equal exit dates.
        for k in range(a+1):
            direct=sum(cnt[t] for t in range(1,k+1))
            clipped=sum(cnt[t] for t in range(k+1,a+1))
            co=tuple(-sum((cnt[i+1]*coords[i][j] for i in range(k)),F(0))for j in range(a-1))
            assert min(co,default=0)>=0
            x=support_all_faces(g,co,v)
            val=Cut(F(direct)+h*clipped+x.a,x.b)
            if best is None or val<best:best=val
    return best

def residual_inclusion(n,c,h,v,lo):
    """Alternative equality test: remove a constant short block and restart at H."""
    if c==0:return True
    for j in range(n-c+1):
        k=n-j
        t=nonnegative(Cut(F(j),v*n*j*k))
        if Cut(t.a+k*h,t.b).compare(lo):continue
        if j and signs(t,j*h)>=0:continue
        if j and signs(t,0)>0:
            # x=1−sqrt(v*n*k/j); v'=0 and m'=1−h+sqrt(v*n*j/k)
            if h<=1 or (h-1)**2<=v*n*j/k:return True
        else:
            m=F(n,k)-h
            vv=F(n*n,k*k)*(v-F(j,n*k))
            if m<0 or vv<0:continue
            if m==0:
                if vv==0:return True
                continue
            if any(allowed(g,u,vv/(m*m))for w,a,g,coords,u in histories(k,c)):return True
    return False

def run():
    counts=Counter()
    for n in range(1,6):
        for c in range(n+1):
            d=n-c
            caps={sum(x[2],F(0)) for x in histories(n,c)}
            tests=caps|{F(0),F(1,24),F(1,8),F(1,4),F(1,2),F(3,5),F(1)}
            for h in (F(1,3),F(1),F(7,4)):
                for b in sorted({d*min(h,F(1))*t/4 for t in range(5)}):
                    top,incl=vertex_oracle(n,c,h,b)
                    # If v=top is unattainable, compare the sharp open threshold from below.
                    t=Cut((b+c*h)/n)
                    for v in sorted(tests|{top,top/2,(1+top)/2}):
                        possible=any(allowed(g,s,v)for _,_,g,co,s in histories(n,c))
                        if possible:
                            u,closed,_=upper_exact(n,c,1,v,h)
                            cmp=u.compare(t)
                            can=(cmp>0 or cmp==0 and closed)
                        else:can=False
                        assert can==(v<top or (v==top and incl)),(n,c,h,b,v,top,incl,can)
                        counts['upper_queries']+=1
                    counts['vertex_programs']+=1
                for v in tests:
                    feasible=any(allowed(g,s,v)for _,_,g,co,s in histories(n,c))
                    for extension in (False,True):
                        try: r=identify(n,c,1,v,h,extension)
                        except ValueError:
                            assert not feasible;counts['incompatible']+=1;continue
                        assert feasible
                        left=face_lower(n,c,h,v,extension)
                        assert left.compare(scale(r.left,n))==0,(n,c,v,h,r,left)
                        assert residual_inclusion(n,c,h,v,left)==r.left_closed,(n,c,v,h,r)
                        if r.left.compare(r.right)==0:counts['singletons']+=1
                        counts['left_closed' if r.left_closed else 'left_open']+=1
                        counts['right_closed' if r.right_closed else 'right_open']+=1
                        if c==0:
                            assert left.compare(complete_sum(n,F(1),v,h))==0
                        counts['intervals']+=1
            for extend in (False,True):
                z=identify(n,c,0,0,1,extend)
                assert signs(z.left,0)==signs(z.right,F(c,n))==0 and z.left_closed==(c==0)and z.right_closed
                counts['zero_mean']+=1
    return dict(counts)

if __name__=='__main__':
    import json
    if not __debug__:raise SystemExit('assertions must be enabled')
    print(json.dumps(run(),sort_keys=True))
