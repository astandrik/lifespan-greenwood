"""Sharp ceiling for the time common to observation and integration, Q.

Only area m and its uncorrected variance v are varied inside a closed box.
Return the ceiling as one exact radical, inclusion, and a residual size.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from observed import Root
from greenwood import Cut,check,classes,require

@dataclass(frozen=True)
class Ceiling:
    value:Root
    closed:bool
    residual_size:int
    area:F
    variance:F
    def permits(self,h):
        if type(h) not in (F,str,int) or F(h)<0:raise ValueError('nonnegative rational horizon')
        h=F(h)
        return self.value>h or (self.value==h and self.closed)
    def printable(self,places=4):
        from reporting import nearest
        v=self.value
        if v.b>0:
            low,high=Cut(-v.a,v.r*v.b*v.b).bracket(places+22)
            return nearest(-high,-low,places)
        return nearest(*Cut(v.a,v.r*v.b*v.b).bracket(places+22),places)

def ceiling(n,c,ml,mh,vl,vh):
    ml,vl,_=check(n,c,ml,vl,1)
    m,vs,_=check(n,c,mh,vh,1)
    require(0<c<n,'the follow-up ceiling requires at least one death and one loss')
    require(ml<=m and vl<=vs,'reversed box')
    require(classes(n,c,m,vl),'incompatible summaries')
    threshold=F(n-c,n*c)*m*m
    v=min(vs,max(vl,threshold))
    if v<=threshold:
        return Ceiling(Root(m,1,F(n*(n-c),c)*v),True,c,m,v)
    assert c>1
    def candidate(k):
        x=F(n,k)
        return Cut(x*m,x*x*(v-F(n-k,n*k)*m*m)*F(k-c+1,k-c))
    y,k=max(((candidate(k),k) for k in range(c+1,n+1)),key=lambda p:p[0])
    assert Cut(F(0))<y
    return Ceiling(Root(y.a,-1,y.b),False,k,m,v)

def fixed(n,c,m,v):
    return ceiling(n,c,m,m,v,v)
