"""Compare compressed death runs to the original one-slope-per-death rule."""
from fractions import Fraction as F
from collections import Counter
import json
from greenwood import words,profile,evaluate,run_cuts,feasible_profile

def by_size(n):
    counts=Counter()
    for c in range(n+1):
        for w in words(n,c):
            counts['words']+=1
            for extend in (False,True):
                steps,g,I=profile(w,extend)
                ceiling=sum(g,F(0))
                for v in sorted({F(0),ceiling/39,ceiling*5/9,ceiling*16/17,ceiling}):
                    if not feasible_profile(g,I,F(1),v):continue
                    # The cap is a linear offset and affects only the winning cut.
                    h=F(2,5) if v<ceiling/6 else F(7,6)
                    all_values=[evaluate(steps,g,F(1),v,h,n,k) for k in range(n+1)]
                    fast=list(run_cuts(steps,g,F(1),v,h,n))
                    assert [k for k,x in fast]==sorted({j for j,p in steps}|{n})
                    for k,x in fast:
                        assert not x.compare(all_values[k]),(w,extend,k,v,x,all_values[k])
                    a=min(all_values)
                    b=min(x for k,x in fast)
                    assert not a.compare(b)
                    assert next(k for k,x in fast if not x.compare(b))==all_values.index(a)
                    counts['reports']+=1
                    counts['scalar_cuts']+=n+1
                    counts['retained_cuts']+=len(fast)
    return dict(counts)

def run(sizes=range(1,9)):
    out=Counter()
    for n in sizes:out.update(by_size(n))
    return dict(out)

if __name__=='__main__':
    import sys
    if len(sys.argv)>1 and sys.argv[1:]!=['--extended']:
        raise SystemExit("python3 -B runcheck.py [--extended]")
    print(json.dumps(run(range(1,13)) if len(sys.argv)>1 else run(),sort_keys=True))
