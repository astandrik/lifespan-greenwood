"""Test the lower inclusion decision by splitting at H, without its closed form."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets
import json
from math import isqrt
from observed import compatible_through,reduced,Root,exact_floor
from rounding import identify_box
from histories import direct

def proper_surd(x):
    return isqrt(x.numerator)**2!=x.numerator or isqrt(x.denominator)**2!=x.denominator

def as_total(n,v):
    return Root(n*v.a,n if v.positive_root else -n,v.b)

def test_forward(count):
    # These histories have no losses before H. The summary must allow the actual total.
    for h in (F(1),F(3,2)):
        atoms=[(F(x),'D') for x in (0,1,2,3)]+[(z,'C')for z in (h,F(2),F(3),F(4))]
        for n in range(1,6):
            for record in multisets(atoms,n):
                if all(e=='D'for x,e in record):continue
                _,c,m,v,_=direct(record,F(3))
                z=sum(min(t,h) for t,e in record)
                assert compatible_through(n,c,m,m,v,v,h,z) is not None
                assert reduced(n,c,m,m,v,v,h,z) is not None
                count['known_records']+=1
    # A strict ceiling. At z = NH, allowing j>0 tied at H cannot rescue a
    # record that the all-residual criterion rules out.
    assert compatible_through(3,2,2,2,'1/2','1/2',1,3) is None
    assert compatible_through(3,2,2,2,'499/1000','1/2',1,3) is not None
    assert compatible_through(2,1,2,2,'1/2','1/2',1,2) is not None
    assert compatible_through(2,1,1,1,'1/8','1/8',1,'3/2') is not None
    assert compatible_through(4,2,1,1,0,0,1,4) is not None

def run(max_n=5):
    count=Counter()
    test_forward(count)
    for n in range(1,max_n+1):
        for c in range(1,n+1):
            # Include compatible and incompatible faces, and collapsing intervals.
            peak=F(n-c,n-c+1)
            caps={F(0),F(1,9),F(1,6),F(1,4),F(1,2),peak,F(2,3),F(1)}
            energies={(x,x)for x in caps}|{(min(t,peak),max(t,peak))for t in caps}
            energies.update([(F(1,8),F(1,4)),(F(1,2),F(3,5))])
            for ml,mh in [(0,0),(0,1),(1,1),(1,F(11,10)),(1,2)]:
                for vl,vh in sorted(energies):
                    for h in [F(1,5),F(1),F(3,2),F(4)]:
                        for ext in (False,True):
                            args=(n,c,ml,mh,vl,vh,h)
                            feasible=vl<peak*mh**2 or (vl==peak*mh**2 and (not mh or n==c or c==1))
                            try:box=identify_box(*args,extension=ext)
                            except ValueError:
                                assert not feasible,args
                                count['incompatible']+=1
                                continue
                            assert feasible
                            z=as_total(n,box.left)
                            # If the infimum belongs then no loss precedes H and the
                            # stop cannot precede H either. Conversely, a witness
                            # with these two properties attains the proposed infimum.
                            possible=compatible_through(*args,z) is not None
                            assert (reduced(*args,z) is not None)==possible
                            assert possible==box.left_closed,(args,z,box,ext)
                            count['admissible']+=1
                            count['included' if possible else 'excluded']+=1
                            count['singleton_input' if ml==mh and vl==vh else 'other_boxes']+=1
                            if proper_surd(box.left.b):
                                count['positive_surd' if box.left.positive_root else 'negative_surd']+=1
    # Totals not selected by an optimizer. Test all candidate prefix sizes
    # returned by the reduced test against the unreduced interval for that k.
    for den in range(1,6):
        for b in (-2,-1,0,1,3):
            for d in (0,1,2,9,11):
                t=Root(F(3,den),F(b,den),F(d,den))
                assert exact_floor(t)<=t<exact_floor(t)+1
    for n in range(2,10):
        for c in range(1,n+1):
            for k in range(c,n+1):
                for z in (Root(k),Root(k,1,F(1,5)),Root(k,-1,F(1,3)),Root(F(3*k,2))):
                    for ml,mh,vl,vh in [(0,1,0,F(1,8)),(1,F(3,2),F(2,7),F(1,2)),
                                       (2,2,F(1,7),F(1,7)),(F(3,4),F(5,4),F(1,6),F(1,6))]:
                        args=(n,c,ml,mh,vl,vh,F(1),z)
                        direct_j=compatible_through(*args)
                        short_j=reduced(*args)
                        assert (direct_j is None)==(short_j is None),args
                        count['specified_total']+=1
                        if short_j is not None:
                            assert compatible_through(*args,only=short_j)==short_j
                            count['witness_size']+=1
    return dict(count)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    print(json.dumps(run(),sort_keys=True))
