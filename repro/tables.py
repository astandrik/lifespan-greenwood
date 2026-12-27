"""Recreate the table rows and diagnostic aggregates from the checked results."""
from pathlib import Path
from fractions import Fraction as F
from reporting import nearest,rounded
import csv,json,sys
from endpoints import Cut,pp
from greenwood import quick

def exact(d,prefix):
    return Cut(F(d[prefix+'_a']),F(d[prefix+'_b']))

def split_bound(n,c,m,v,h):
    d=n-c
    cases=[]
    for k in range(d+1):
        f=d-k
        u=pp(Cut(f*m,n*f*(n-f)*v))
        cases.append(Cut((k*h+u.a)/n,u.b/(n*n)))
    return min(cases)

def width(a,b):
    lo,hi=a.bracket(23)
    ll,hh=b.bracket(23)
    return ll-hi,hh-lo

def analyze(file):
    with file.open(newline='') as f:plates=list(csv.DictReader(f))
    assert len(plates)==584 and len({(p['h'],p['plate'])for p in plates})==584
    agg=[]
    for h in [30,60]:
        for censor in (False,True):
            select=[r for r in plates if int(r['h'])==h and (int(r['c'])>0)==censor]
            sums=[(F(0),F(0))]*4
            strict=[0,0,0];left=0;right=0;single=0
            for row in select:
                m,v=F(row['mu']),F(row['greenwood_variance'])
                a,b=quick(int(row['n']),int(row['c']),m,v,F(h))
                lo=exact(row,'radical')
                hi=exact(row,'upper')
                mid=split_bound(int(row['n']),int(row['c']),m,v,F(h))
                assert a.compare(lo)<=0 and mid.compare(lo)<=0 and hi.compare(Cut(b))<=0
                strict[0]+=int(a<lo)
                strict[1]+=int(mid<lo)
                strict[2]+=int(hi<Cut(b))
                single+=int(lo.compare(hi)==0)
                left+=int(row['lower_closed'])
                right+=int(row['upper_closed'])
                raw=F(row['data_upper_exact'])-F(row['data_lower_exact'])
                widths=[width(a,Cut(b)),width(mid,Cut(b)),width(lo,hi),(raw,raw)]
                assert raw>=0 and int(row['data_lower_closed'])==int(raw==0)
                for i,(l,u) in enumerate(widths):
                    sums[i]=(sums[i][0]+l,sums[i][1]+u)
            bands=[(l/len(select),u/len(select))for l,u in sums]
            def report(precision):return [nearest(l,u,precision) for l,u in bands]
            agg.append(dict(H=h,censored=censor,plates=len(select),mean_widths=report(5),
                        table=report(3),reference=report(15),
                        strict_improvement=strict,lower_attained=left,upper_attained=right,
                        identified_points=single))
    return agg
def write(dest,name,content):
    with (dest/name).open('x',encoding='utf-8')as f:f.write(content)

def run(src,dest):
    assert __debug__
    a=analyze(src/'plates.csv')
    assert a[1]['table'][1]=='2.809' and a[1]['reference'][1]=='2.808503010495059'
    write(dest,'plate_stats.json',json.dumps(a,indent=2)+'\n')
    tab=[]
    for row in a:
        f='Yes' if row['censored']else 'No'
        tab.append(' & '.join([str(row['H']),f,str(row['plates']),*row['table'],str(row['identified_points'])])+r'\\')
    write(dest,'widths.tex','\n'.join(tab)+'\n')
    z=json.loads((src/'summary.json').read_text())
    tabs=[]
    for u in z['rows']:
        m=u['KM']
        tabs.append(' & '.join(['1'if u['row']<30 else'2','Control'if u['row'] in (12,32)else r'\textit{pat-4}',
                     str(u['N']),str(u['c']),u['m'],u['s'],*[rounded(Cut(F(m[t]['a']),F(m[t]['b'])),4) for t in ('lo','hi')]])+r'\\')
    write(dest,'summaryrows.tex','\n'.join(tabs)+'\n')
    tabs=[]
    for u in z['contrasts']:
        name={'quick':'Moment bound','case':'Complete cases','KM':'Greenwood'}[u['method']]
        ij={None:'---',True:'Yes',False:'No'}
        tabs.append(' & '.join([str(u['series']),name,u['lower_6_down'],u['upper_6_up'],
                      ij[u['lo_included']],ij[u['hi_included']]])+r'\\')
    write(dest,'contrasts.tex','\n'.join(tabs)+'\n')
    with (src/'words.csv').open()as stream:orders=list(csv.DictReader(stream))
    tabs=[]
    for k in orders:
        t=r'\texttt{'+k['word']+'} & $'+k['G']+'$ & '
        if k['feasible']=='1':
            a,b=F(k['a']),F(k['b'])
            t+=f"{k['cut']} & $"+str(a)+(''if not b else (r'-\sqrt{'+str(b)+'}'))+'$ & '+rounded(Cut(a,b),5)
        else:t+=r'--- & Infeasible & ---'
        tabs.append(t+r'\\')
    write(dest,'orders.tex','\n'.join(tabs)+'\n')
    print('PASS generated four tables and plate statistics')
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
