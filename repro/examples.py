"""Exact small examples, simulations with no random draws, and figure inputs."""
from fractions import Fraction as F
from reporting import rounded
from greenwood import Cut,words,profile,feasible_profile,evaluate,run_cuts
from endpoints import identify,regular_box
from rounding import identify_box,val,Value,active
from constant import kernel,risk_ratio,bound
from pathlib import Path
import itertools as it
import json,csv,sys
def approx(x):
    return rounded(x,11)
def save(path,rows):
    with path.open('x',newline='')as stream:
        w=csv.DictWriter(stream,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def eq(x,y):
    return x.compare(Cut(F(y)))==0
def check_exact(r,l,u,lc,uc):
    assert eq(r.left,l) and eq(r.right,u)and (r.left_closed,r.right_closed)==(lc,uc),r

def check_three():
    rows=[]
    for i in range(241):
        v=F(i,360)
        a=identify(3,1,1,v,3)
        if v<=F(1,6):l=min(Cut(F(2,3)),Cut(F(1),3*v/2))
        elif v<F(1,2):l=Cut(F(2,3))
        else:l=Cut(F(1))
        u=Cut(F(5,3)) if v<F(1,2) else Cut(F(3,2),(18*v-3)/36)
        assert not a.left.compare(l)and not a.right.compare(u)
        assert a.left_closed==(v==F(2,3)) and a.right_closed
        rows.append(dict(v=v,x=float(v),l=approx(l),u=approx(u),left_closed=int(a.left_closed),
                         right_closed=int(a.right_closed),word=a.word))
    return rows

def box_tests():
    ncomp=0
    for n in range(1,5):
        for c in range(n+1):
            for m,v in it.product([F(0),F(1),F(2)],[F(0),F(1,6),F(1,2),F(2,3),F(1)]):
                for ex in (False,True):
                    try:
                        t=identify(n,c,m,v,2,ex)
                    except ValueError:
                        try:identify_box(n,c,m,m,v,v,2,ex)
                        except ValueError:continue
                        raise AssertionError
                    b=identify_box(n,c,m,m,v,v,2,ex)
                    assert not b.left.compare(val(t.left)) and not b.right.compare(val(t.right))
                    assert (b.left_closed,b.right_closed)==(t.left_closed,t.right_closed)
                    ncomp+=1
    t=identify_box(3,1,1,'11/10','1/8','1/4',4)
    assert not t.left.compare(Value(F(1,2)))and not t.right.compare(Value(F(31,15)))
    assert not t.left_closed and t.right_closed and t.variance==F(1,6)
    assert all(t.left<val(identify(3,1,m,v,4).left)
               for m in (1,'11/10')for v in ('1/8','1/4'))
    b=identify_box(3,1,1,'11/10','1/2','3/5',4)
    assert not b.left.compare(Value(F(2,3)))and not b.right.compare(Value(F(31,15)))
    assert not b.left_closed and b.right_closed
    q=identify_box(3,1,1,1,'1/2','3/5',4)
    assert not q.left.compare(Value(F(1)))
    # This box first becomes feasible at an irrational mean.
    b=identify_box(2,0,1,2,'3/4',1,5)
    assert b.left.positive_root and b.left.b==F(3,2)and b.left_closed
    # The regularity inequality is weak. Test both flags on its boundary.
    for ex in (False,True):
        p,u,inc,_=regular_box(4,1,1,'11/10','1/4','1/2',1,ex)
        b=identify_box(4,1,1,'11/10','1/16','1/4',1,ex)
        assert not b.left.compare(val(p.left)) and not b.right.compare(val(u))
        assert (b.left_closed,b.right_closed)==(p.left_closed,inc)
        if not ex:
            assert not b.left.compare(Value(F(1,4))) and not b.left_closed
            assert not b.right.compare(Value(F(83,80),F(219,12800))) and inc
    try:regular_box(4,1,1,'11/10','1/4','501/1000',1)
    except ValueError:pass
    else:raise AssertionError('out-of-range fast path must fail')
    try:identify_box(2,0,1,1,1,1,1)
    except ValueError:pass
    else:raise AssertionError('geometrically nonempty, incompatible box')
    b=identify_box(3,1,1,1,'1/4','1/4','1/5')
    assert not b.left.compare(Value(F(2,15))) and b.left_closed
    return ncomp

def counterexample():
    rows=[]
    for w in words(5,2):
        p,g,I=profile(w)
        v,h=F(1,5),F(1,2)
        row=dict(word=w,G=sum(g,F(0)),feasible=int(feasible_profile(g,I,F(1),v)),
                 cut='',a='',b='',infimum='')
        if row['feasible']:
            vals=[evaluate(p,g,F(1),v,h,5,k)for k in range(6)]
            value=min(vals); row.update(cut=vals.index(value),a=value.a,b=value.b,infimum=approx(value))
            target=Cut(F(3,5),F(9,40))
            if w=='DCDCD':assert not value.compare(target)
            else:assert target<value
        rows.append(row)
    assert len(rows)==10 and sum(t['feasible']for t in rows)==9
    return rows

def date_restriction():
    # D before C at a tie: constraining a loss date differs from fixing a word.
    out=[]
    for w in words(5,2):
        slots,g,I=profile(w)
        assert feasible_profile(g,I,F(1),F(1,12))
        lo,k=min((evaluate(slots,g,F(1),F(1,12),F(1),5,k),k)for k in range(6))
        if w=='DDCCD':assert not lo.compare(Cut(F(1),F(2,5)))
        elif w=='DCCDD':assert not lo.compare(Cut(F(9,20),F(1,240)))
        else:assert Cut(F(9,20),F(1,240))<lo
        out.append(dict(word=w,G=sum(g,F(0)),cut=k,a=lo.a,b=lo.b,infimum=approx(lo)))
    assert Cut(F(1),F(2,5))<Cut(F(9,20),F(1,240))
    return out

def conditional(n,c,rho):
    rows=[]
    for w in words(n,c):
        _,g,I=profile(w)
        if not feasible_profile(g,I,F(1),rho):continue
        y=tuple(n-i for i,t in enumerate(w[:-1]) if t=='D')
        p,gg=kernel(y)
        rates=[F(k)/pj for k,pj in zip(y,p)]
        inf=risk_ratio(y)
        filled=[min(rho,gg[i+1])-min(rho,gg[i])for i in range(len(g))]
        sup=sum(j*k for j,k in zip(rates,filled))/rho
        ends=[0]+[i for i in range(1,len(g))if rates[i]!=rates[i-1]]+[len(g)]
        means=[sum(filled[i:j])/sum(g[i:j])for i,j in zip(ends,ends[1:])]
        ok=(all(i>j for i,j in zip(means,means[1:]))and
            (0 not in I or means[0]<1)and(len(g)not in I or means[-1]>0))
        rows.append(dict(word=w,G=gg[-1],infimum=inf,supremum=sup,
                         left_closed=int(len(set(rates))==1),right_closed=int(ok)))
    return rows

def run(dest):
    assert __debug__
    check_exact(identify(3,1,'5/4','1/6',3),'3/4','11/6',False,True)
    check_exact(identify(2,1,1,'1/8',1),'3/4','3/4',True,True)
    check_exact(identify(2,1,1,'1/8',1,True),'1/2','3/4',False,True)
    z=identify(4,1,1,'2/9',1)
    assert not z.right_closed and eq(z.right,'3/4') and z.upper_classes==(0,)
    a=identify(4,2,1,'37/72',3)
    assert not a.right_closed and eq(a.right,'25/16') and a.upper_classes==(1,)
    b=identify(3,1,1,'37/72',3)
    assert b.right_closed
    # The relaxation requires a feasible word, not merely a compatible report.
    _,g,I=profile('DCD')
    assert sum(g)==F(1,6) and not feasible_profile(g,I,F(1),F(1,4))
    _,g,I=profile('CDD')
    assert feasible_profile(g,I,F(1),F(1,4))
    # A zero-reward tail can carry positive energy.
    slots,g,I=profile('DDDD')
    assert g[0]+sum(g[1:])*F(5,8)==F(1,2)
    assert eq(dict(run_cuts(slots,g,F(1),F(1,2),F(2),4))[1],'3/2')
    # Zero-energy words are not available at positive requested energy.
    _,g,strict=profile('CD')
    assert not g and strict==[0]
    assert not active(g,strict,F(1),F(1,8),F(1,8))
    sub=identify_box(2,1,1,1,'1/8','1/8',1)
    assert not sub.left.compare(Value(F(3,4))) and sub.left_closed
    # At t=0, the j deaths at zero must precede all losses at zero.
    for n in range(2,21):
        for j in range(1,n):
            p=F(n-j,n)
            G=sum(F(1,i*(i-1))for i in range(n-j+1,n+1))
            assert p*(1-p)/(p*p*G)==n
    ncomp=box_tests()
    three=check_three()
    z=counterexample()
    a=conditional(6,2,F(7,12))
    assert len(a)==9 and min(t['infimum']for t in a)==F(132,37)
    assert max(t['supremum']for t in a)==5
    assert not any(t['left_closed'] for t in a if t['infimum']==F(132,37))
    assert any(t['right_closed'] for t in a if t['supremum']==5)
    assert {r['infimum']for r in conditional(3,2,F(1,6))}=={2,3}
    assert all(r['infimum']==r['supremum']for r in conditional(3,2,F(1,6)))
    save(dest/'three.csv',three)
    save(dest/'words.csv',z)
    save(dest/'loss_dates.csv',date_restriction())
    save(dest/'ratios.csv',a)
    save(dest/'constant.csv',[dict(n=n,c=c,factor=bound(n,max(2,n-c)),
        exact=float(bound(n,max(2,n-c))),coarse=2*n/(2+c))
        for n in [20,75] for c in range(n)])
    return dict(three_person_grid=len(three),five_person_orders=len(z),compatibility_checks=ncomp,
                conditional_ratio_words=len(a))

if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),sort_keys=True))
