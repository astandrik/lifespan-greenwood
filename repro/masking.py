"""Compare the inverse calculation with the original records and one artificial loss.

Only plate-level outputs are saved. All means use archived event-time units.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import csv,sys,json
from greenwood import Cut,quick,ZERO
from endpoints import identify
from tables import split_bound,width
from followup import fixed,ceiling
from reporting import nearest
from plates import HASH,load,summarize,complete

SOURCE='https://citpaging.org/static/downloads/by_dataset/citp_dataset_NatureComm_manual_baseline.csv'
HASH2='7029ba7ddbd9ccc48b1c777c8000d02b8232aeeb77cd13dae2c3452fa7c0575b'
SALT='km-readout-2026|'
T=F(10)

def load_records(p,digest):
    if sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError('wrong data release')
    with p.open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))

def held(p,original):
    z=load_records(p,HASH2)
    assert len(z)==26333
    assert len({x['death_id'] for x in z})==len(z)
    assert all(x['dataset_name']=='NatureComm_manual_baseline' and x['doi']=='10.1038/ncomms14256' for x in z)
    assert all(x['Dead'] in ('0','1') and int(x['Dead'])+int(x['Censor'])==1 for x in z)
    assert all(F(x['DeathAge'])>=0 for x in z)
    assert all(x['DeathNoCen']==x['DeathAge'] for x in z if x['Dead']=='1')
    for field in ['plate_id','death_id','experiment_id','observation_id']:
        assert {x[field] for x in z}.isdisjoint(x[field] for x in original),field
    groups=defaultdict(list)
    for x in z:groups[x['plate_id']].append(x)
    assert len(groups)==740
    out={}
    flow={k:{'plates':0,'records':0} for k in
          ('prior_loss','under_three','none_after_day_ten','included')}
    def log(reason,items):
        flow[reason]['plates']+=1
        flow[reason]['records']+=len(items)
    for name,items in sorted(groups.items()):
        if any(x['Censor']!='0' for x in items):
            log('prior_loss',items)
            continue
        assert all(x['Dead']=='1' for x in items)
        if len(items)<3:
            log('under_three',items)
            continue
        assert all(len({x[f] for x in items})==1 for f in ['StartDate','Strain','experiment_id','Lab'])
        pool=[x for x in items if F(x['DeathAge'])>T]
        if not pool:
            log('none_after_day_ten',items)
            continue
        log('included',items)
        def key(x):return sha256((SALT+x['death_id']).encode('utf-8')).digest(),x['death_id']
        taken=min(pool,key=key)
        masked=[(T,0) if x is taken else (F(x['DeathAge']),1) for x in items]
        assert F(taken['DeathAge'])>T and sum(1-e for t,e in masked)==1
        out[name]=masked,[F(x['DeathAge'])for x in items]
    assert len(out)==89 and sum(len(t) for w,t in out.values())==3143
    assert sum(v['records'] for v in flow.values())==len(z)
    assert sum(v['plates'] for v in flow.values())==len(groups)
    return out,flow

def nonnegative(n,c,m,v,h):
    """Sharp two-moment comparison for the fitted law, then subtract cH/N."""
    if m==0:return Cut(ZERO)
    if 2*m*h<=m*m+n*v:
        return Cut(max(ZERO,h*m*m/(m*m+n*v)-F(c,n)*h))
    return quick(n,c,m,v,h)[0]

def row(name,source,w,truth,h):
    n,c,m,v=summarize(w)
    assert c and n>c
    raw,top=complete(w,h)
    a=identify(n,c,m,v,h)
    l,u=a.left,a.right
    assert l.compare(Cut(raw))<=0 and u.compare(Cut(top))>=0
    if not u.compare(Cut(top)):assert a.right_closed
    if raw==top and not l.compare(Cut(raw)):assert a.left_closed
    known=''
    if truth:
        z=sum(min(x,h) for x in truth)/n
        assert l<Cut(z) or (not l.compare(Cut(z)) and a.left_closed)
        assert Cut(z)<u or (not u.compare(Cut(z)) and a.right_closed)
        assert raw<z<=top
        known=str(z)
    q,ub=quick(n,c,m,v,h)
    nn=nonnegative(n,c,m,v,h)
    cb=split_bound(n,c,m,v,h)
    assert q.compare(nn)<=0 and nn.compare(l)<=0 and cb.compare(l)<=0
    assert u.compare(Cut(ub))<=0
    end=fixed(n,c,m,v)
    first=min(x for x,e in w if not e)
    assert end.permits(first)
    result=dict(study=source,plate=name,h=h,n=n,c=c,m=m,v=v,first_loss=first,
                max_Q=end.printable(8),max_Q_closed=int(end.closed),can_reach=int(end.permits(h)),
                reached=int(first>=h),truth=known,dates_low=raw,dates_high=top,
                left_a=l.a,left_b=l.b,right_a=u.a,right_b=u.b,
                left_in=int(a.left_closed),right_in=int(a.right_closed))
    bands=[width(q,Cut(ub)),width(nn,Cut(ub)),width(cb,Cut(ub)),width(l,u),(top-raw,top-raw)]
    gains=[width(base,l)for base in (q,nn,cb)]
    return result,bands,gains

def group(rows):
    def mean(values,digits):
        lo=sum(l for l,u in values)/len(values)
        hi=sum(u for l,u in values)/len(values)
        return nearest(lo,hi,digits)
    def minimum(values):return nearest(min(v[0]for v in values),min(v[1]for v in values),10)
    widths=list(zip(*(x[1]for x in rows)))
    gains=list(zip(*(x[2]for x in rows)))
    return dict(count=len(rows),means=[mean(v,10)for v in widths],table=[mean(v,3)for v in widths],
                min_lower_gain=[minimum(v)for v in gains],strict_lower=[sum(p>0 for p,q in v)for v in gains],
                distinct_Cauchy_MV=sum(x[1][0]!=x[1][1]for x in rows),
                at_least_H_possible=sum(r[0]['can_reach']for r in rows),
                at_least_H_actual=sum(r[0]['reached']for r in rows))

def run(source,other,dest):
    original=load_records(source,HASH)
    assert Counter((t['Censor'],t['Dead'],t['ObsReason'])for t in original)=={
        ('1','0','1 lost, 0 bag, 0 ext.'):15,('0','1','0 lost, 0 bag, 0 ext.'):8831}
    assert all(t['DeathNoCen']=='NA' for t in original if t['Censor']=='1')
    orig={plate:(rec,[])for plate,rec in sorted(load(source).items()) if any(e==0 for t,e in rec)}
    assert len(orig)==12
    masked,flow=held(other,original)
    with (dest/'selection.json').open('x') as f:
        f.write(json.dumps(flow,indent=2)+'\n')
    studies={'ALM':orig,'Manual':masked}
    out=[]
    stats={}
    for study,groups in studies.items():
        for h in (30,60):
            entries=[row(name,study,rec,truth,F(h))for name,(rec,truth)in groups.items()]
            tag=study+str(h)
            stats[tag]=group(entries)
            out.extend(r[0]for r in entries)
    with (dest/'masking.csv').open('x',newline='')as f:
        writer=csv.DictWriter(f,list(out[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(out)
    return stats
if __name__=='__main__':
    p1,p2,folder=map(Path,sys.argv[1:])
    result=run(p1,p2,folder)
    with (folder/'masking.json').open('x')as f:
        f.write(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
