"""Build vector figures only from the checked data tables."""
import os
os.environ.setdefault('SOURCE_DATE_EPOCH','1798308000')
os.environ.setdefault('MPLBACKEND','Agg')
import csv,sys
from fractions import Fraction as F
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import orx_figstyle as fs
import numpy as np
fs.use_style()
plt.rcParams['svg.hashsalt']='capped-lifetime-2026-v1'
base=Path(__file__).resolve().parent
src=Path(sys.argv[1])if len(sys.argv)>1 else base.parent.parent/'validation'
dest=Path(sys.argv[2])if len(sys.argv)>2 else base
def data(name):
    with (src/name).open()as f:return list(csv.DictReader(f))
blue,orange,green,red=(fs.PALETTE[k]for k in ('blue','orange','green','red'))
slate='#294558'
tint='#d8eaf3'
def step():
    rows=data('three.csv')
    assert len(rows)==241
    series=np.array([(float(x['x']),float(x['l']),float(x['u']))for x in rows])
    fig,ax=plt.subplots(figsize=(fs.TEXT,2.45),layout='constrained')
    for a,b in [(0,60),(61,179),(180,240)]:
        x,y,z=series[a:b+1].T
        if a==61:
            x=np.r_[1/6,x,.5];y=np.r_[y[0],y,y[-1]];z=np.r_[z[0],z,z[-1]]
        ax.fill_between(x,y,z,color=tint,zorder=0)
        ax.plot(x,z,c=blue,lw=1.65)
        ax.plot(x,y,c=red,lw=1.55,ls=(0,(4,1.6)))
    for t in (1/6,.5):
        ax.axvline(t,c=slate,linewidth=.68,linestyle=':',zorder=1)
    # Filled: value of a boundary function at this variance, even when the
    # lower limit is not attained. Hollow: the other one-sided limit.
    for t,v,color,filled in [(1/6,.5,red,True),(1/6,2/3,red,False),
                             (.5,2/3,red,False),(.5,1.,red,True),
                             (.5,5/3,blue,False),(.5,series[180,2],blue,True)]:
        ax.plot([t],[v],marker='o',ms=4,mew=1.0,mec=color,mfc=color if filled else 'white',zorder=6)
    ax.set_xticks([0,2/27,1/6,1/3,1/2,2/3],['0','2/27','1/6','1/3','1/2','2/3'])
    ax.set_xlim(-.012,2/3+.01);ax.set_ylim(.39,1.94)
    ax.set_yticks([.5,2/3,1,4/3,5/3],['1/2','2/3','1','4/3','5/3'])
    ax.set_xlabel('Reported Greenwood variance  $v$  (days²)')
    ax.set_ylabel('Capped mean  (days)')
    ax.text(.033,1.753,'Supremum',color=blue,fontsize=8,fontweight='bold')
    ax.text(.246,.52,'Infimum',color=red,fontsize=8,fontweight='bold')
    ax.text(.21,1.12,'Compatible means',color=slate,fontsize=8)
    fs.save(fig,str(dest/'changes'))
def count():
    rows=data('constant.csv')
    fig,ax=plt.subplots(figsize=(fs.TEXT,2.45),layout='constrained')
    q=[r for r in rows if r['n']=='75']
    assert len(q)==75
    for key,lab,col,ls in [('exact','Optimal count bound',blue,'-'),('coarse','Per-jump inequality',red,'--')]:
        ax.plot([int(t['c'])for t in q],[float(t[key])for t in q],c=col,lw=1.7,ls=ls,label=lab)
    ax.legend(frameon=False,loc='upper right',fontsize=8)
    ax.set_ylabel('Lower factor  (subjects)')
    ax.set_xlabel('Censored subjects  $c$  out of 75')
    ax.set_xticks([0,5,10,20,30,40,50,60,74])
    ax.set_yticks([0,15,30,45,60,75])
    ax.set_xlim(-1,75);ax.set_ylim(0,78)
    ax.grid(axis='y',lw=.38,c='#d5dde3',zorder=-1)
    fs.save(fig,str(dest/'factor'))
def plates():
    raw=data('plates.csv')
    fig,axes=plt.subplots(1,2,figsize=(fs.TEXT,3.25))
    fig.subplots_adjust(left=.123,right=.926,top=.843,bottom=.175,wspace=.115)
    for j,h in enumerate(['30','60']):
        ax=axes[j]
        w=[r for r in raw if r['c']!='0' and r['h']==h]
        assert len(w)==12
        for i,z in enumerate(w):
            y=11-i
            for (l,u,color,weight,off,ls)in [
                    ('quick_lower','quick_upper','#8d9ba3',1.,.21,':'),
                    ('infimum','supremum',blue,2.65,0.,'-'),
                    ('data_lower','data_upper',red,1.1,-.21,'-')]:
                x0,x1=float(z[l]),float(z[u])
                ax.plot([x0,x1],[y+off]*2,lw=weight,c=color,ls=ls,solid_capstyle='butt')
                if l=='data_lower':
                    ax.plot([x0,x1],[y+off]*2,marker='o',ms=2.4,c=color,lw=0,markeredgewidth=0)
        ax.set_ylim(-.61,11.61);ax.set_xlim(14.7,30)
        ax.set_xticks([15,18,21,24,27,30])
        ax.set_yticks(list(range(11,-1,-1)),[z['plate'][-4:]for z in w] if not j else [z['c'] for z in w])
        ax.grid(axis='x',lw=.34,c='#d3dce2')
        ax.tick_params(axis='y',length=0)
        ax.text(.5,1.025,f'Cap of {h} days',transform=ax.transAxes,ha='center',va='bottom',
                fontsize=8,fontweight='bold',color=slate)
        ax.set_xlabel('Capped mean  (days)')
        if not j:ax.set_ylabel('Plate ID suffix')
        else:
            ax.yaxis.tick_right()
            ax.yaxis.set_label_position('right')
            ax.set_ylabel('Censored  (count)')
    artificial=[Line2D([],[],color='#8d9ba3',lw=1.,ls=':',label='Moment bound'),
                Line2D([],[],color=blue,lw=2.65,label='Sharp from summary'),
                Line2D([],[],color=red,lw=1.1,marker='o',ms=2.4,label='Observed dates')]
    fig.legend(handles=artificial,ncol=3,loc='upper center',frameon=False,
               bbox_to_anchor=(.52,1.005),fontsize=7.2)
    fs.panel_labels(axes)
    fs.save(fig,str(dest/'plates'))
def sustained():
    rows=data('follow_curve.csv')
    plate=[r for r in data('masking.csv') if r['study']=='ALM' and r['h']=='60']
    assert len(plate)==12 and len(rows)==302
    fig,(a,b)=plt.subplots(1,2,figsize=(fs.TEXT,2.65))
    fig.subplots_adjust(left=.11,right=.965,bottom=.18,top=.87,wspace=.40)
    # Closed and open branches are not joined across the critical report.
    x=np.array([float(F(r['variance'])) for r in rows])
    q=np.array([float(r['ceiling'])for r in rows])
    a.plot(x[:101],q[:101],color=blue,lw=1.65)
    a.plot(x[101:],q[101:],color=red,lw=1.6,ls='--')
    a.axvline(x[100],linestyle=':',color=slate,lw=.7)
    for i in (100,101,len(q)-1):
        a.plot(x[i],q[i],marker='o',markersize=4,markeredgewidth=1,
               markerfacecolor=blue if i==100 else 'white',markeredgecolor=blue if i==100 else red)
    a.set_xlim(-.015,.516);a.set_ylim(-.08,1.66)
    a.set_xticks([0,1/6,1/3,1/2],['0','1/6','1/3','1/2'])
    a.set_yticks([0,.5,1,1.5]);a.grid(axis='y',color='#d3dce2',lw=.45)
    a.set_xlabel('Greenwood variance  (days²)');a.set_ylabel('Latest possible time  (days)')
    a.text(.278,1.19,'Attained',color=blue,fontsize=8)
    a.annotate('',xy=(.122,1.41),xytext=(.272,1.223),arrowprops=dict(arrowstyle='-',lw=.7,color=blue))
    a.text(.215,.585,'Limit only',color=red,fontsize=8)
    a.annotate('',xy=(.28,.284),xytext=(.318,.55),arrowprops=dict(arrowstyle='-',lw=.7,color=red))
    for idx,z in enumerate(plate):
        y=11-idx
        left,right=float(F(z['first_loss'])),float(z['max_Q'])
        b.plot([left,right],[y,y],color='#8f9da6',lw=.88)
        b.plot(left,y,marker='o',ms=3.4,mew=0,color=red)
        b.plot(right,y,marker='s',ms=3.3,mew=0,color=blue)
    b.set_xlim(9,65);b.set_xticks([10,20,30,40,50,60]);b.set_ylim(-.7,11.7)
    b.set_yticks(list(range(11,-1,-1)),[z['plate'][-4:] for z in plate],fontsize=6)
    b.tick_params(axis='y',length=0)
    for h in (30,60):b.axvline(h,color=slate,lw=.6,zorder=0,ls=':')
    b.set_xlabel('First loss  (days)');b.set_ylabel('Plate ID suffix')
    marks=[Line2D([],[],marker='o',color=red,ms=4,ls='',label='Recorded'),
           Line2D([],[],marker='s',color=blue,ms=4,ls='',label='Maximum')]
    b.legend(handles=marks,ncol=2,frameon=False,fontsize=7.1,handletextpad=.12,
             columnspacing=.45,loc='lower center',bbox_to_anchor=(.5,.995),borderaxespad=0)
    fs.panel_labels([a,b])
    fs.save(fig,str(dest/'followup'))

if __name__=='__main__':
    step()
    count()
    plates()
    sustained()
