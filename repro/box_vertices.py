"""Small exact audit, independent of the chosen corner and compressed upper words.

Upper test: enumerate a full polytope in the mean and tail areas at each
threshold, keeping the strict calendar gaps. Lower test: enumerate vertices
of the polytope in squared gap differences, project to reports, then use
exact face enumeration at each extreme projected report. It shares only the
small-case representation, rational primitives and face solver in crosscheck.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from functools import lru_cache
from collections import Counter
import json
from crosscheck import histories,solve,dot,support_all_faces
from observed import Root
from rounding import identify_box

@lru_cache(None)
def upper_sections(n,c,h,b,ml,mh):
    d=n-c
    intervals=[]
    for w,a,g,coords,strict in histories(n,c):
        unit=tuple(F(i==0)for i in range(a))
        opts=[(unit,ml),(tuple(-x for x in unit),-mh)]
        for i in range(a):
            row=tuple(F(int(j==i)-int(j==i+1)) for j in range(a))
            opts.append((row,F(0)))
        # Sum of first k death dates plus (d-k) H must reach b.
        if b>d*h:continue
        for k in range(1,d+1):
            row=(F(k),)+tuple(sum(r[j]for r in coords[:k]) for j in range(a-1))
            opts.append((row,b-(d-k)*h))
        if ml==mh:
            bases=((opts[0],)+others for others in combinations(opts[2:],a-1))
        else:
            bases=combinations(opts,a)
        values={}
        for sys in bases:
            x=solve(sys)
            if x is None or x in values:continue
            if not all(dot(x,row)>=rhs for row,rhs in opts):continue
            seq=x+(F(0),)
            gaps={j for j in range(a) if seq[j]>seq[j+1]}
            val=sum((t*r*r for t,r in zip(g,x[1:])),F(0))
            values[x]=val,gaps
        if not values:continue
        attainable=set().union(*(q[1] for q in values.values()))
        if not set(strict)<=attainable:continue
        # Mixing vertices gives a single point meeting all mandatory gaps.
        # The variance is strictly convex in the z coordinates.
        # On a maximizing face with z fixed, larger m helps the only gap
        # that can then vary. Existence at either endpoint needs a vertex.
        for_top=max(q[0]for q in values.values())
        assert min(q[0]for q in values.values())==0
        flags={v for v,u in values.values() if set(strict)<=u}
        intervals.append((for_top,for_top in flags,0 in flags))
    return tuple(intervals)

@lru_cache(None)
def report_vertices(g,strict,ml,mh,vl,vh):
    # Squared gaps b_i >= 0 have sum m^2 and sum G_i b_i = v.
    # A vertex has at most two positive coordinates.
    G=[F(0)]
    for item in g:G.append(G[-1]+item)
    points=set()
    possible=set()
    def add(m2,v,indices):
        if ml*ml<=m2<=mh*mh and vl<=v<=vh:
            points.add((m2,v))
            possible.update(indices)
    add(F(0),F(0),())
    for i,gi in enumerate(G):
        totals={ml*ml,mh*mh}
        if gi:totals.update((vl/gi,vh/gi))
        for t in totals:
            if t>0:add(t,gi*t,(i,))
        for j in range(i):
            for t in {ml*ml,mh*mh}:
                for v in {vl,vh}:
                    if G[j]*t<v<gi*t:add(t,v,(j,i))
    if not set(strict)<=possible:return ()
    # Keep projected polygon corners. Edges can only be horizontal, vertical
    # or the sloping ceiling. On the latter energy is saturated. On the
    # other two, scaling or increasing energy improves towards an endpoint.
    return tuple(sorted((t,v)for t,v in points if
        sum((t in {ml*ml,mh*mh},v in {vl,vh},v==G[-1]*t and G[-1]>0))>=2))

def lower_candidates(n,c,h,ml,mh,vl,vh,ext):
    for w,a,g,coords,strict in histories(n,c):
        for sq,v in report_vertices(g,strict,ml,mh,vl,vh):
            if not sq:
                yield Root(0)
                continue
            counts=Counter()
            k=0
            for i,letter in enumerate(w):
                if letter=='D':k+=1
                counts[a if i==n-1 and letter=='C' and not ext else k]+=1
            p,q=isqrt(sq.numerator),isqrt(sq.denominator)
            if (p*p,q*q)!=(sq.numerator,sq.denominator):
                assert v==sum(g)*sq
                last=Root(0,1+sum(coords[-1]),sq)
                yield min(last,last.common(h))*F(counts[a],n)
                continue
            mean=F(p,q)
            for j in range(a+1):
                k=sum(counts[i]for i in range(1,j+1))
                clipped=sum(counts[i]for i in range(j+1,a+1))
                reward=tuple(-sum((counts[i+1]*coords[i][t] for i in range(j)),F(0))
                             for t in range(a-1))
                face=support_all_faces(g,reward,v/sq)
                yield Root(((face.a+k)*mean+clipped*h)/n,-mean/n,face.b)

def cmp(x,target):
    # Sign of x.a + x.b * sqrt(x.r) - target. Square only after sign checks.
    y=target-x.a
    if x.b==0 or not x.r:return -y.sgn()
    if x.b>0:
        if y<0:return 1
        return (x.b*x.b*x.r-y.sq()).sgn()
    if y>0:return -1
    return (y.sq()-x.b*x.b*x.r).sgn()

def run():
    counts=Counter()
    for n in range(1,5):
        for c in range(n+1):
            for h in [F(1,3),F(1),F(2)]:
                for ml,mh in [(F(0),F(1)),(F(1),F(1)),(F(1),F(11,10))]:
                    # Include lower-dimensional, incompatible and irrational faces.
                    pairs={(F(0),F(0)),(F(0),F(1)),(F(1,8),F(1,4)),
                           (F(1,2),F(3,5)),(F(3,4),F(1))}
                    for _,_,g,_,_ in histories(n,c):
                        peak=sum(g,F(0))
                        pairs.add((peak,peak))
                        pairs.add((peak*mh*mh,peak*mh*mh+F(1,19)))
                    thresholds={(n-c)*min(mh,h)*i/3 for i in range(4)}
                    top={b:upper_sections(n,c,h,b,ml,mh)for b in thresholds}
                    for vl,vh in sorted(pairs):
                        for ext in (False,True):
                            args=n,c,ml,mh,vl,vh,h
                            candidates=list(lower_candidates(n,c,h,ml,mh,vl,vh,ext))
                            try:y=identify_box(*args,extension=ext)
                            except ValueError:y=None
                            assert (y is not None)==bool(candidates),(args,ext,y,candidates[:1])
                            if y:
                                z=Root(y.left.a,1 if y.left.positive_root else -1,y.left.b)
                                assert min(cmp(x,z) for x in candidates)==0,(args,ext,y)
                                counts['infimum_checks']+=1
                                counts['vertex_cut_values']+=len(candidates)
                            else:counts['empty_checks']+=1
                            if ext:continue
                            for b,chances in top.items():
                                oracle=any((vl<t or (vl==t and upper_ok)) and (vh>0 or lower_ok)
                                           for t,upper_ok,lower_ok in chances)
                                ok=False
                                if y:
                                    t=(b+c*h)/n
                                    delta=(Root(y.right.a,-1,y.right.b)-t).sgn()
                                    ok=(delta>0 or delta==0 and y.right_closed)
                                assert ok==oracle,(args,b,y,chances)
                                counts['upper_thresholds']+=1
    return dict(counts)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    print(json.dumps(run(),sort_keys=True))
