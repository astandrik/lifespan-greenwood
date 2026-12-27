"""Conditional illustration. A reported SEM is not itself a formula.
No files downloaded. Run with the original Supplementary Table 1 DOCX.
"""
import sys, zipfile, hashlib, re, json
from pathlib import Path
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from endpoints import Cut, complete_sum, upper_exact, regular_box, times
from greenwood import quick, require
from reporting import nearest,rounded,outward_difference
DOC_SHA='590050634e07ec2d6ed405af8eeae6c6702686c129b0e38a5e1133ee823962e4'
DOC_URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13894032.1/PHY2-14-e71265-s002.docx'
DELTA=F(1,2000)
def extract(source):
    require(hashlib.sha256(source.read_bytes()).hexdigest()==DOC_SHA,'unexpected source version')
    with zipfile.ZipFile(source)as archive:
        table=ET.fromstring(archive.read('word/document.xml')).findall('.//{*}tbl')
    assert len(table)==1
    def getrow(i):
        r=table[0].findall('{*}tr')[i-1]
        return [''.join(t.text or '' for t in x.findall('.//{*}t')).strip()for x in r.findall('{*}tc')]
    out=[]
    assert 'SEM' in getrow(1)[1] and 'assayed/total' in getrow(1)[4]
    for i in (12,16,32,36):
        arm,ms,med,q75,obs,pval,panel=getrow(i)
        assert ('pat-4' in arm)==(i in [16,36]) and (i in [16,36] or 'Empty Vector' in arm)
        m,s=map(F,re.split(r'\s*±\s*',ms))
        d,n=map(int,obs.split('/'))
        out.append((i,n,n-d,m,s))
    return out

def dec(x):
    return {'a':str(x.a),'b':str(x.b),'approx':rounded(x,9)}

def one(n,c,m,e,h,kind):
    d=n-c
    ml,mh=m-DELTA,m+DELTA
    sl,sh=e-DELTA,e+DELTA
    if kind=='KM':
        lower,upper,flag,win=regular_box(n,c,ml,mh,sl,sh,h)
        return lower.left,upper,dict(word=lower.word,k=lower.cut,upper_classes=win,
             lower_included=lower.left_closed,upper_included=flag)
    if kind=='case':
        # Treat observed failures as a complete sample with conventional sample SE.
        # Censor dates for the c other subjects are unknown and can all be zero.
        vlow, vhigh=F(d-1,d)*sl**2,F(d-1,d)*sh**2
        l=times(complete_sum(d,ml,vhigh,h),F(1,n))
        u=times(upper_exact(d,0,mh,vlow,h)[0],F(d,n))
        return l,Cut(u.a+F(c,n)*h,u.b),{'lower_included':c==0,'upper_included':True}
    raise ValueError(kind)
def make(source,dest):
    assert __debug__
    h=F(60)
    inputs=extract(source)
    assert [(n,c)for _,n,c,*r in inputs]==[(75,2),(67,0),(56,2),(65,1)]
    rows=[];contrasts=[]
    for i,n,c,m,se in inputs:
        assert (se+DELTA)**2<(m-DELTA)**2*(F(1,c+1)-F(1,n))
        row=dict(row=i,N=n,c=c,m=nearest(m,m,3),s=nearest(se,se,3))
        arms={}
        arms['quick']=(quick(n,c,m-DELTA,(se+DELTA)**2,h)[0],Cut(quick(n,c,m+DELTA,(se-DELTA)**2,h)[1]),{})
        for kind in ('KM','case'):
            arms[kind]=one(n,c,m,se,h,kind)
        for kind,(l,u,meta) in arms.items():
            row[kind]=dict(lo=dec(l),hi=dec(u),**meta)
        rows.append(row)
        print(i, 'KM',row['KM']['lo']['approx'],row['KM']['hi']['approx'],flush=True)
        if i in [12,32]:reference=arms
        else:
            for kind,(l,u,meta) in arms.items():
                a,b,rmeta=reference[kind]
                contrasts.append(dict(series=1 if i==16 else 2,method=kind,
                     lower_6_down=outward_difference(l,b,6,True),upper_6_up=outward_difference(u,a,6,False),
                     lower_2_down=outward_difference(l,b,2,True),upper_2_up=outward_difference(u,a,2,False),
                     lo_included=(meta['lower_included'] and rmeta['upper_included']) if meta else None,
                     hi_included=(meta['upper_included'] and rmeta['lower_included']) if meta else None))
    with dest.open('x')as f:
        f.write(json.dumps(dict(rows=rows,contrasts=contrasts),indent=2)+'\n')
    print(contrasts)
if __name__=='__main__':make(*map(Path,sys.argv[1:]))
