"""Exact finite-cohort mean bounds from area and Greenwood uncertainty.

Examples (no network, no third-party packages):
  python3 -B capbounds.py 3 1 5/4 3 --variance 1/6
  python3 -B capbounds.py 3 1 1 4 --mean-high 11/10 --variance 1/8 --error-high 1/4
The high endpoint has the type of the chosen input (SE or variance).
"""
import argparse,json
from fractions import Fraction as F
from math import isqrt
from endpoints import identify, upper_exact
from rounding import identify_box
from followup import ceiling
from observed import reduced

def exact(x):
    if not x.b:return str(x.a)
    p,q=isqrt(x.b.numerator),isqrt(x.b.denominator)
    plus=getattr(x,'positive_root',False)
    if p*p==x.b.numerator and q*q==x.b.denominator:
        return str(x.a+(1 if plus else -1)*F(p,q))
    if plus:return 'sqrt('+str(x.b)+')'
    return str(x.a)+' - sqrt('+str(x.b)+')'

def exact_root(q):
    p,d=isqrt(q.r.numerator),isqrt(q.r.denominator)
    if not q.b or p*p==q.r.numerator and d*d==q.r.denominator:
        return str(q.a+q.b*F(p,d))
    assert abs(q.b)==1
    return str(q.a)+(' + ' if q.b>0 else ' - ')+'sqrt('+str(q.r)+')'

def describe(l,u,lc,uc):
    ans={'unit':'time per original subject','supremum':exact(u),'upper_included':uc}
    if l is not None:
        ans.update(infimum=exact(l),lower_included=lc)
        ans['interval']=('[' if lc else '(')+exact(l)+', '+exact(u)+(']' if uc else ')')
    return ans

def ratio(text):
    try:
        return F(text)
    except (ValueError,ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError('use an integer, decimal or fraction with a nonzero denominator') from exc

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N',type=int)
    parser.add_argument('c',type=int)
    parser.add_argument('mean',type=ratio)
    parser.add_argument('cap',type=ratio)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--variance',type=ratio)
    group.add_argument('--se',type=ratio)
    parser.add_argument('--mean-high',type=ratio)
    parser.add_argument('--error-high',type=ratio,help='upper endpoint in the same units as --variance or --se')
    parser.add_argument('--extension',action='store_true',help='allow extending survival beyond the final observation')
    query=parser.add_mutually_exclusive_group()
    query.add_argument('--upper-only',action='store_true',help='skip the enumeration for the lower bound')
    query.add_argument('--follow-up',action='store_true',help='maximum time with no prior loss and the curve integrated at least that far, 0 < c < N')
    query.add_argument('--observed-total',type=ratio,help='test one TOTAL with no loss before the cap and stop >= cap, c >= 1')
    parser.add_argument('--limit',type=int,default=150000,help='maximum number of orders for the lower algorithm')
    x=parser.parse_args()
    try:
        n,c,h,ml=x.N,x.c,x.cap,x.mean
        mh=x.mean_high if x.mean_high is not None else ml
        vl=x.variance if x.se is None else x.se
        vh=x.error_high if x.error_high is not None else vl
        if ml<0 or ml>mh or vl<0 or vl>vh:raise ValueError('nonnegative ordered bounds required')
        if x.se is not None:vl,vh=vl*vl,vh*vh
        if x.follow_up:
            t=ceiling(n,c,ml,mh,vl,vh)
            if h<=0:raise ValueError('cap must be positive')
            a={'sup_Q':exact_root(t.value),'attained':t.closed,'can_reach_cap':t.permits(h),
               'area_used':str(t.area),'variance_used':str(t.variance)}
        elif x.observed_total is not None:
            j=reduced(n,c,ml,mh,vl,vh,h,x.observed_total)
            a={'compatible_with_complete_followup':j is not None,'possible_early_prefix':j}
        elif x.upper_only:
            u,b,w=upper_exact(n,c,mh,vl,h)
            a=describe(None,u,None,b)
        else:
            if ml!=mh or vl!=vh:
                t=identify_box(n,c,ml,mh,vl,vh,h,x.extension,x.limit)
            else:t=identify(n,c,ml,vl,h,x.extension,x.limit)
            a=describe(t.left,t.right,t.left_closed,t.right_closed)
        a['stop']='may extrapolate' if x.extension else 'supported'
        print(json.dumps(a,indent=2))
    except ValueError as exc:parser.error(str(exc))

if __name__=='__main__':main()
