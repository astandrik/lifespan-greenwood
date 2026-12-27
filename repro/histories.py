"""Forward tests on complete ordered exit records with ties and censoring.

Enumerate multisets; use the grouped product formula without the inverse
program's parameterization. For each supplied summary, the whole interval
from the actual rows must be contained in the reconstructed set.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from collections import Counter
from functools import lru_cache
from endpoints import identify
from greenwood import Cut
from constant import bound
from rounding import identify_box,val

@lru_cache(None)
def cached(n,c,m,v,h,ext):
    return identify(n,c,m,v,h,ext)
def direct(word,tau):
    n=len(word)
    c=sum(e=='C'for x,e in word)
    table=Counter(word)
    p=F(1);before=F(0);area=F(0)
    steps=[]
    remaining=n
    atoms=[]
    for t in sorted({x for x,e in word if x<=tau}):
        area+=p*(t-before)
        d=table[t,'D']
        if d:
            if d<remaining:steps.append((area,F(d,remaining*(remaining-d))))
            atoms.append((t,p*d/remaining))
            p*=F(remaining-d,remaining)
        remaining-=d+table[t,'C']
        before=t
    m=area+p*(tau-before)
    atoms.append((tau,p))
    assert sum(a for t,a in atoms)==1 and sum(t*a for t,a in atoms)==m
    V=sum(a*(t-m)**2 for t,a in atoms)
    v=sum(((m-m1)**2*g for m1,g in steps),F(0))
    if v:
        assert bound(n,max(2,n-c))*v<=V<=n*v
        if c and n-c>=3:assert bound(n,n-c)*v<V
    else:assert V==0
    supported=not p or max(x for x,e in word)>=tau
    return n,c,m,v,supported
def run():
    if not __debug__:raise ValueError('assertions must be enabled')
    counts=Counter()
    atoms=[(F(t),e) for e,tt in [('D',[0,1,2]),('C',[0,1,2,3])]for t in tt]
    for n in range(1,6):
        for w in cwr(atoms,n):
            counts['histories']+=1
            _,c,m,v,supp=direct(w,F(2))
            counts['supported']+=int(supp)
            counts['mixed_ties']+=int(any((t,'C')in w and (t,'D')in w for t in range(3)))
            counts['censor_after_stop']+=int((3,'C') in w)
            for h in [F(1,2),F(3,2),F(2),F(3)]:
                original_lo=sum(min(t,h) for t,e in w)/n
                original_hi=sum(min(t,h) if e=='D'else h for t,e in w)/n
                for ext in ([False,True] if supp else [True]):
                    a=cached(n,c,m,v,h,ext)
                    cmp=a.left.compare(Cut(original_lo))
                    assert cmp<=0,(w,h,ext,a)
                    if original_hi==original_lo and not cmp: assert a.left_closed
                    cmp=a.right.compare(Cut(original_hi))
                    assert cmp>=0 and (cmp or a.right_closed),(w,h,ext,a)
                    counts['full_containment']+=1
    # A lattice of reports inside closed boxes, no assumption that the lattice
    # finds an optimum. At exact equality a closed input cannot become open.
    for n in range(1,5):
        for c in range(n+1):
            for ext in [False,True]:
                for ml,mh,vl,vh in [(0,1,0,0),(0,2,0,1),(1,2,F(1,6),F(1,2)),
                                   (1,1,F(1,2),F(2,3)),(1,F(11,10),F(1,2),F(3,5))]:
                    try:b=identify_box(n,c,ml,mh,vl,vh,1,ext)
                    except ValueError:b=None
                    for m in {ml,mh,(F(ml)+mh)/2}:
                        for v in {vl,vh,(F(vl)+vh)/2}:
                            try:a=cached(n,c,m,v,F(1),ext)
                            except ValueError:continue
                            assert b is not None
                            assert b.left.compare(val(a.left))<=0 and b.right.compare(val(a.right))>=0
                            if a.left_closed and b.left.compare(val(a.left))==0:assert b.left_closed
                            if a.right_closed and b.right.compare(val(a.right))==0:assert b.right_closed
                            counts['box_containment']+=1
    # Negative controls: disallow the prohibited boundary and wrong aggregation.
    for x in [(4,2,1,'2/3',1),(2,2,1,'1/8',1),(3,1,0,1,1)]:
        try:identify(*x)
        except ValueError:counts['rejected']+=1
        else:raise AssertionError(x)
    return dict(counts)

if __name__=='__main__':
    import json
    print(json.dumps(run(),sort_keys=True))
