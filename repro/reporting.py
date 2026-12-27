"""One-step printing from rational enclosures. Each assertion certifies the last digit."""
from fractions import Fraction as F

def digits(k,places):
    sign='-' if k<0 else ''
    a,b=divmod(abs(k),10**places)
    return sign+str(a)+'.'+str(b).zfill(places)

def nearest(lo,hi,places):
    assert lo<=hi
    s=10**places
    k=round(lo*s)
    if k!=round(hi*s):
        raise ArithmeticError('ambiguous last digit, tighten enclosure')
    return digits(k,places)

def rounded(x,places):
    return nearest(*x.bracket(places+18),places)

def outward_difference(left,right,places,lower):
    a,b=left.bracket(places+22)
    c,d=right.bracket(places+22)
    s=10**places
    p,q=(a-d)*s,(b-c)*s
    direct=F.__floor__ if lower else F.__ceil__
    if direct(p)!=direct(q):
        raise ArithmeticError('decimal boundary straddled')
    return digits(direct(p),places)
