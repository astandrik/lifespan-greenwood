"""Additional reproducible figure inputs and the withhold-one table."""
import csv,json,sys
from fractions import Fraction as F
from pathlib import Path
from followup import fixed,ceiling
from reporting import nearest
from masking import nonnegative
from greenwood import Cut, quick

def run(src,out):
    r=json.loads((src/'masking.json').read_text())
    # The branch switch is important in general even though neither
    # censored benchmark needs it at the two prespecified horizons.
    assert nonnegative(2,0,F(1),F(1,2),F(1,4)).a==F(1,8)
    assert quick(2,0,1,'1/2','1/4')[0].compare(Cut(F(0)))==0
    with (out/'maskedrows.tex').open('x') as f:
        for tag in ['ALM30','ALM60','Manual30','Manual60']:
            x=r[tag]
            assert x['distinct_Cauchy_MV']==0 and x['strict_lower']==[x['count']]*3
            t=x['table'];g=x['min_lower_gain']
            # Round the minimum gain to three places with agreement
            # certified by the first ten printed places.
            gg=[nearest(F(u)-F(1,10**10),F(u)+F(1,10**10),3)for u in g[1:]]
            label='Archive' if tag.startswith('ALM') else 'Masked'
            f.write(' & '.join([label,tag[-2:],str(x['count']),*t[1:],*gg])+r'\\'+'\n')
    with (out/'follow_curve.csv').open('x',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('variance','approach','ceiling','attained'))
        for j in range(301):
            v=F(j,600)
            if j<300:
                q=fixed(3,2,1,v)
                w.writerow((str(v),'value',q.printable(10),int(q.closed)))
            # Plot the two one-sided limits, explicitly outside the feasible branch.
            if j in (100,300):
                from followup import Ceiling
                from observed import Root
                lim=Ceiling(Root(1,-1,2*v),False,3,F(1),v)
                w.writerow((str(v),'limit',lim.printable(10),0))
    # A reproducible conditional check, only under the KM encoding.
    rows=json.loads((src/'summary.json').read_text())['rows']
    qs=[]
    for r in rows:
        if not r['c']:continue
        delta=F(1,2000)
        m,s=F(r['m']),F(r['s'])
        t=ceiling(r['N'],r['c'],m-delta,m+delta,(s-delta)**2,(s+delta)**2)
        qs.append(dict(row=r['row'],endpoint=t.printable(10),attained=t.closed,
                       can_reach_day_60=t.permits(60)))
    assert [t['can_reach_day_60']for t in qs]==[False,False,True]
    (out/'conditional_q.json').write_text(json.dumps(qs,indent=2)+'\n')
    print('PASS follow-up curve, comparison rows, conditional Q caps')

if __name__=='__main__':run(*map(Path,sys.argv[1:]))
