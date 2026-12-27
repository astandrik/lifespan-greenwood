"""Finite experiment on the two smallest ratio values. No research files, no input data."""
from math import lcm, comb
from itertools import combinations
from fractions import Fraction as F
from collections import Counter

def solve(n):
    # Every risk subset is visited once per applicable terminal class.
    D=lcm(*range(1,n+1))
    scores={d:{} for d in range(3,n)}
    total=0
    for k in range(2,n):
        for occupied in combinations(range(2,n+1),k):
            q,y,g=1,1,0
            for x in occupied:
                q*=x
                y*=x-1
                g+=D//(x-1)-D//x
            key=F(D*(q-y),y*g)
            for r in (0,1):
                d=k+1-r
                if d not in scores:continue
                total+=1
                s=scores[d]
                if len(s)>=3 and key>max(s):continue
                s.setdefault(key,[]).append((occupied,r,g))
                if len(s)>3:del s[max(s)]
    assert total==sum(comb(n,d)for d in scores)
    out=Counter(words=total,counts=len(scores))
    for d,s in scores.items():
        c=n-d
        u=c+2
        high=tuple(range(u+2,n+1))
        s0,s1,*rest=sorted(s)
        assert s[s0]==[((2,u+1)+high,0,D//2+D//u-D//n)],(n,d,'min',s0,s[s0])
        assert s[s1]==[((2,u)+high,0,D//2+D//(u+1)-D//n+D//(u-1)-D//u)],(n,d,'next',s1,s[s1])
        g1=F(1,2)+F(1,u)-F(1,n)+F(2,(u-1)*u*(u+1))
        assert s1==(F(2*n*u,(u+1)*(u-1))-1)/g1
        out['second_consecutive']+=int(s[s1][0][0]==tuple(range(2,d+1)))
        if (n,d)==(6,4):assert s1==F(132,37)
    return dict(out)


def run():
    result=Counter()
    for n in range(4,21):result.update(solve(n))
    return dict(result)

if __name__=='__main__':
    import json
    if not __debug__:raise SystemExit('enable assertions')
    print(json.dumps(run(),sort_keys=True))
