"""Masked summary benchmark on the published CITP plate-level survival file.

No internet operations. Usage: python3 -B plates.py SOURCE.csv OUTPUT.csv
OUTPUT must be a new path. Only identifiers, aggregate statistics and bounds are emitted.
"""
import csv
import sys
from pathlib import Path
from collections import defaultdict, Counter
from hashlib import sha256
from fractions import Fraction as F
from greenwood import Cut, upper, quick, require, ZERO, ONE
from endpoints import identify

HASH='434498be99c454f2aaee9cd17448af0faa3affa515762f69f7e9b03e50c9731f'
URL='https://citpaging.org/static/downloads/by_dataset/citp_dataset_ALM_NP1_PG_RVL.csv'

def load(path):
    require(sha256(path.read_bytes()).hexdigest()==HASH,'wrong file version')
    plates=defaultdict(list)
    ids=set()
    with path.open(encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream):
            event=int(row['Dead'])
            t=F(row['DeathAge'])
            assert t>=0 and event in (0,1) and event+int(row['Censor'])==1
            assert row['dataset_name']=='ALM_NP1_PG_RVL'
            assert row['doi']=='10.1007/s11357-019-00108-9'
            assert row['death_id'] not in ids
            ids.add(row['death_id'])
            plates[row['plate_id']].append((t,event))
    assert len(ids)==8846 and len(plates)==292
    assert Counter(sum(1-e for t,e in group) for group in plates.values())=={0:280,1:9,2:3}
    return plates

def summarize(group):
    """Grouped Kaplan--Meier and the tail-area formula, failures first."""
    counts=defaultdict(Counter)
    for t,e in group:
        counts[t][e]+=1
    n=len(group)
    y,p,previous=n,ONE,ZERO
    steps=[]
    m=ZERO
    for t,row in sorted(counts.items()):
        m+=p*(t-previous)
        d=row[1]
        if 0<d<y:
            steps.append((F(d,y*(y-d)),m))
        p*=F(y-d,y)
        y-=d+row[0]
        previous=t
    v=sum((g*(m-w)**2 for g,w in steps),ZERO)
    return n,sum(1-e for t,e in group),m,v

def complete(group,h):
    n=len(group)
    lo=sum(min(t,h) for t,e in group)/n
    hi=sum(min(t,h) if e else F(h) for t,e in group)/n
    return lo,hi

def fmt(x):
    return f'{float(x):.10f}'

def rows(plates):
    for label,group in sorted(plates.items()):
        n,c,m,v=summarize(group)
        for h in (30,60):
            rawlo,rawhi=complete(group,h)
            result=identify(n,c,m,v,h)
            lo,w,k=result.left,result.word,result.cut
            hi0,hi1,_=upper(n,c,m,v,h,digits=14)
            cheap,cheap_hi=quick(n,c,m,v,h)
            assert cheap.compare(lo)<=0 and lo.compare(type(lo)(rawlo))<=0
            assert rawhi<=hi1<=cheap_hi
            assert Cut(hi0).compare(result.right)<=0 and result.right.compare(Cut(hi1))<=0
            assert Cut(rawhi).compare(result.right)<=0 and result.right.compare(Cut(cheap_hi))<=0
            if rawlo==rawhi and not result.left.compare(Cut(rawlo)):
                assert result.left_closed
            if not result.right.compare(Cut(rawhi)):
                assert result.right_closed
            l0,l1=lo.bracket(14)
            q0,q1=cheap.bracket(14)
            assert l1-l0<=F(1,10**14) and hi1-hi0<=F(1,10**14)
            assert rawlo<=rawhi and (rawlo==rawhi)==all(e or t>=h for t,e in group)
            yield dict(plate=label,n=n,c=c,h=h,mu=str(m),greenwood_variance=str(v),
                data_lower_exact=str(rawlo),data_upper_exact=str(rawhi),data_lower_closed=int(rawlo==rawhi),
                quick_lower=fmt(q0),infimum=fmt(l0),data_lower=fmt(rawlo),
                data_upper=fmt(rawhi),supremum=fmt(hi1),quick_upper=fmt(cheap_hi),
                cut=k,word=w,radical_a=str(lo.a),radical_b=str(lo.b),
                supremum_inner=str(hi0),supremum_outer=str(hi1),
                upper_a=str(result.right.a),upper_b=str(result.right.b),
                lower_closed=int(result.left_closed),upper_closed=int(result.right_closed),
                lower_strict=int(cheap<lo),upper_strict=int(result.right<Cut(cheap_hi)))

def main():
    source,dest=map(Path,sys.argv[1:])
    data=list(rows(load(source)))
    assert len(data)==584
    with dest.open('x',newline='')as f:
        out=csv.DictWriter(f,list(data[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(data)
    print('PASS',len(data),'rows; known-history completion ranges contained; SHA256',sha256(dest.read_bytes()).hexdigest())

if __name__=='__main__':
    main()
