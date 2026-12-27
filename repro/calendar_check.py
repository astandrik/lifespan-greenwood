"""Post hoc check of missing calendar fields. No substitution for event ages."""
from pathlib import Path
from datetime import date
from collections import Counter,defaultdict
from fractions import Fraction as F
import sys,json
from masking import load_records,HASH,HASH2,load,row,group

def dates(labels):
    no=set()
    b=defaultdict(set)
    n=0
    omit=0
    for a in labels:
        p=a['plate_id']
        b[p].add(a['StartDate'])
        if a['StartDate']=='NA':
            assert a['ObsDate']=='NA'
            no.add(p)
            n+=1
            omit+=int(a['Censor'])
        else:
            delta=(date.fromisoformat(a['ObsDate'])-date.fromisoformat(a['StartDate'])).days
            assert F(delta)<=F(a['DeathAge'])<F(delta+1)
    assert all(len(u)==1 for u in b.values())
    return dict(rows=n,plate_count=len(no),excluded_flags=omit,excluded=sorted(no))
if not __debug__: raise SystemExit('assertions must be enabled')
source,other=map(Path,sys.argv[1:])
raw=load_records(source,HASH)
nat=load_records(other,HASH2)
dig=dict(alm=dates(raw),manual=dates(nat))
d=load(source)
for h in [30,60]:
 eligible=[row(k,'ALM',w,[],F(h))for k,w in sorted(d.items())if k not in dig['alm']['excluded'] and any(not e for t,e in w)]
 dig[str(h)]=group(eligible)
print(json.dumps(dig,indent=2))
