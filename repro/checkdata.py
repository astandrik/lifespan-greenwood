"""Exact second calculation for the 584 + 178 + 4 supported KM inputs in the paper.

Standard library only. This module does not import the bounds implementation.
It specializes to the strictly regular data here. It is not a general calculator.
"""
import csv
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import lcm,comb
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'validation'

def sign(x):
    return int(x>0)-int(x<0)

def affine(a,b,t):
    """Sign of a + b sqrt(t)."""
    if t==0 or b==0:return sign(a)
    if a==0 or sign(a)==sign(b):return sign(b)
    return sign(a)*sign(a*a-b*b*t)

def compare(a,b,ref):
    """Compare a - sqrt(b) with the reference c - sqrt(t)."""
    c,t=ref
    p=a-c
    if affine(p,1,t)<0:return -1
    return affine(p*p+t-b,2*p,t)

def simple(j,n,m,v):
    # Lower bound on any total of j deaths. For a complete sample it is exact
    # for the j smallest, including a possible truncation at zero.
    a=j*m
    b=n*j*(n-j)*v
    return (0,0) if a*a<=b else (a,b)

def complete(n,m,v,h,ref):
    signs=[]
    for j in range(n+1):
        a,b=simple(j,n,m,v)
        signs.append(compare(a+(n-j)*h,b,ref))
    return min(signs)

def check_upper(n,c,m,v,h,ref,counts):
    d=n-c
    A=d*m
    J=d*m*m+d*d*v
    bound=d*min(m,h)+c*h
    if compare(bound,0,ref)==0:
        # Equal mass d-point construction with c early losses, no cap loss.
        if m<=h:
            z,y=divmod(A,h)
            top=z*h*h+y*y
        else:
            top=(A-(d-1)*h)**2+(d-1)*h*h
        # Strict slack allows a positive first date if losses are present.
        assert J<=top and (not c or J<top)
        counts['upper_at_moment_bound']+=1
        return
    # The remaining rows here have no losses. The largest square sum at
    # clipped total b in (jH,(j+1)H) is
    # (A-b+H)^2+(j-1)H^2+(b-jH)^2. Check the radical by its two coefficients.
    assert c==0 and ref[1]>0 and compare(bound,0,ref)>0
    j=sum(compare(k*h,0,ref)<0 for k in range(1,n+1))
    assert 1<=j<n and compare((j+1)*h,0,ref)>0
    a,b=ref
    assert A+h-a==a-j*h
    assert 2*(a-j*h)**2+2*b+(j-1)*h*h==J
    counts['upper_interior']+=1

def profile(n,lost,den):
    # Positions are zero based. The last exit is a supported main date
    # even when the last exit is a censoring.
    J=[i for i in range(n-1) if i not in lost]+[n-1]
    inverse=[F(1)]
    gx=[0]
    for i in J[:-1]:
        y=n-i
        inverse.append(inverse[-1]*y/(y-1))
        gx.append(gx[-1]+den//(y-1)-den//y)
    scale=lcm(*(p.denominator for p in inverse))
    inv=[int(p*scale) for p in inverse]
    return J,gx,inv,scale

def chord_maximum(gx,gy,den,scale,m,v):
    """Construct a supporting polygon, independently of the PAVA stack.

    From each knot choose the farthest point of maximal secant slope. Each
    chord dominates the skipped prefix sums. Summation by parts bounds the
    reward for every decreasing vector, with equality for block constants.
    """
    i=0
    last=len(gx)-1
    parts=[]
    while i<last:
        u=i+1
        dx=gx[u]-gx[i]
        dy=gy[u]-gy[i]
        for j in range(i+2,last+1):
            a,b=gx[j]-gx[i],gy[j]-gy[i]
            if b*dx>=dy*a:
                u,dx,dy=j,a,b
        assert dx>0 and dy>=0
        if dy==0:break
        g=F(dx,den)
        reward=F(dy,scale)
        slope=reward/g
        if parts:assert parts[-1][2]>slope
        parts.append((g,reward,slope))
        i=u
    # Enumerate possible saturated prefixes. The first crossing must
    # simultaneously satisfy the inequalities on both sides of the cap.
    weight=sum((t[0] for t in parts),F(0))
    if v>=m*m*weight:
        assert v<=m*m*F(gx[-1],den)
        return m*sum((t[1] for t in parts),F(0)),F(0)
    for p in range(len(parts)):
        tail=parts[p:]
        q=sum((s*r for g,r,s in tail),F(0))
        left=v-m*m*sum((g for g,r,s in parts[:p]),F(0))
        if left<0:continue
        if left*tail[0][2]**2>m*m*q:continue
        if p and left*parts[p-1][2]**2<m*m*q:continue
        return m*sum((r for g,r,s in parts[:p]),F(0)),q*left
    raise AssertionError('no admissible support chord')

def check_lower(n,c,m,v,h,ref,counts):
    if not c:
        assert complete(n,m,v,h,ref)==0
        counts['complete_lower']+=1
        return True
    # A strict pruning test independent of the order. At least k-c of
    # the first k exits are deaths. Skip only when they force a larger total.
    keep=[]
    for k in range(n+1):
        a,b=simple(max(0,k-c),n,m,v)
        if compare(a+(n-k)*h,b,ref)<=0:keep.append(k)
    assert keep
    counts['orders']+=comb(n,c)
    counts['pruned']+=(n+1-len(keep))*comb(n,c)
    den=lcm(*range(1,n+1))
    hit=False
    for lost in combinations(range(n),c):
        J,gx,inv,scale=profile(n,lost,den)
        assert v<m*m*F(gx[-1],den)
        for k in keep:
            # Direct multiplicity in the first k observations of each gap.
            b0=max(k-J[0],0)
            gy=[b0*scale-max(k-j,0)*a for j,a in zip(J,inv)]
            reward,r2=chord_maximum(gx,gy,den,scale,m,v)
            relation=compare((n-k)*h+m*b0-reward,r2,ref)
            assert relation>=0,(n,c,lost,k)
            hit=hit or relation==0
            counts['chord_cuts']+=1
    assert hit
    if c>1:return False
    return (h<=m or (h-m)**2<=n*(n-1)*v) and complete(n,m,v,h,ref)==0

def check(n,c,m0,m1,v0,v1,h,lo,hi,flags,counts):
    assert n-c>=2 and m1>=m0>0 and 0<v0<=v1<m0*m0*(F(1,c+1)-F(1,n))
    l=(n*lo[0],n*n*lo[1])
    u=(n*hi[0],n*n*hi[1])
    lc=check_lower(n,c,m0,v1,h,l,counts)
    check_upper(n,c,m1,v0,h,u,counts)
    assert (lc,True)==flags

def run():
    counts=Counter()
    controls=set()
    with (DATA/'plates.csv').open(newline='') as src:
        for z in csv.DictReader(src):
            m,v,h=map(F,(z['mu'],z['greenwood_variance'],z['h']))
            lower=F(z['radical_a']),F(z['radical_b'])
            upper=F(z['upper_a']),F(z['upper_b'])
            flags=z['lower_closed']=='1',z['upper_closed']=='1'
            args=(int(z['n']),int(z['c']),m,m,v,v,h)
            check(*args,lower,upper,flags,counts)
            key=(z['c'],upper[1]>0)
            if key not in controls:
                controls.add(key)
                # No input file is changed. Shift one endpoint or flip one flag.
                for mode in range(6):
                    l,u,f=lower,upper,flags
                    shift=(-1)**mode*F(1,10**12)
                    if mode<2:l=(l[0]+shift,l[1])
                    elif mode<4:u=(u[0]+shift,u[1])
                    elif mode==4:f=(not f[0],f[1])
                    else:f=(f[0],not f[1])
                    try:check(*args,l,u,f,Counter())
                    except AssertionError:counts['rejected_perturbations']+=1
                    else:raise AssertionError(('false acceptance',key,mode))
            counts['plate_horizons']+=1
    with (DATA/'masking.csv').open(newline='') as src:
        for z in csv.DictReader(src):
            if z['study']!='Manual':continue
            m,v,h=map(F,(z['m'],z['v'],z['h']))
            l=(F(z['left_a']),F(z['left_b']))
            u=(F(z['right_a']),F(z['right_b']))
            flags=z['left_in']=='1',z['right_in']=='1'
            check(int(z['n']),int(z['c']),m,m,v,v,h,l,u,flags,counts)
            actual=F(z['truth'])
            a=compare(actual,F(0),l)
            b=compare(actual,F(0),u)
            assert (a>0 or (not a and flags[0])) and (b<0 or (not b and flags[1]))
            counts['known_outcomes']+=1
    assert counts['known_outcomes']==178
    delta=F(1,2000)
    for z in json.loads((DATA/'summary.json').read_text())['rows']:
        m,s=F(z['m']),F(z['s'])
        item=z['KM']
        lower=F(item['lo']['a']),F(item['lo']['b'])
        upper=F(item['hi']['a']),F(item['hi']['b'])
        check(z['N'],z['c'],m-delta,m+delta,(s-delta)**2,(s+delta)**2,F(60),
              lower,upper,(item['lower_included'],item['upper_included']),counts)
        counts['conditional_rows']+=1
    assert counts['plate_horizons']==584 and counts['conditional_rows']==4
    assert len(controls)==4 and counts['rejected_perturbations']==24
    return dict(counts)

if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    print(json.dumps(run(),sort_keys=True))
