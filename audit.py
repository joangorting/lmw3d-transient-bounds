"""Reconcile two independent passes and certify scalar consequences by integer arithmetic."""
import json, math, sys, struct
from fractions import Fraction as Q
from pathlib import Path
from itertools import zip_longest

cases='1-40-5-nom 2-40-5-nom 4-10-20-nom 4-40-20-nom 4-40-5-nom 4-40-5-bar 4-40-5-low 4-40-5-high'.split()
ref={5:1690,10:2010,20:2565,30:2056,40:1213,50:754,60:579}
S=10**10
T=2394000000
B=10**12
def check(ok,tag):
    if not ok: raise ValueError(tag)
def row(s):
    check(s is not None,'COUNT')
    v=list(map(int,s.split()))
    check(len(v)==19,'FIELDS')
    check(0<=v[2]<=10**9,'COST')
    check(all(0<x<=y<100*S and y-x<=20 for x,y in zip(v[3::2],v[4::2])),'PAIR')
    return v
def merge(c,p):
    total=a=md=mp=0
    delta=Q(2,10**8)
    for s,t in zip_longest(c,p):
        u,v=row(s),row(t)
        check(u[:2]==v[:2],'PARTITION')
        check(u[0]==a and a<u[1]<=60*T,'CONTINUITY')
        diff=max(abs(i-j) for i,j in zip(u[3:],v[3:]))
        check(diff<=5,'POWER_PARITY')
        cost=abs(u[2]-v[2])
        check(cost<=100000,'COST_PARITY')
        md=max(cost,md);mp=max(diff,mp)
        total+=max(u[2],v[2])
        check(total<B//1000,'TOTAL')
        factor=(1-delta)*(1-Q(total,B))/(1+delta)
        lower=[math.floor(min(i,j)*factor) for i,j in zip(u[3::2],v[3::2])]
        upper=[math.ceil(max(i,j)/factor) for i,j in zip(u[4::2],v[4::2])]
        yield [a,u[1],total,md,mp,*lower,*upper]
        a=u[1]
    check(a==60*T,'END')
def split(x,t):
    l=[];r=[]
    while x:
        l.append(x[0]);r.append(x[-1])
        x=[i+(j-i)*t for i,j in zip(x,x[1:])]
    return l,r[::-1]
def peak(curves):
    # Subdivide both polynomials near all possible maximizers.
    lo=max(max(x[0],x[-1]) for a,b,x,y in curves)
    hi=lo;spans=[]
    stack=curves[:]
    while stack:
        a,b,x,y=stack.pop()
        if max(y)<lo:continue
        lo=max(lo,x[0],x[-1])
        if b-a>T//1000 and (max(y)>max(y[0],y[-1])+1 or b-a>T//100):
            left,right=split(x,Q(1,2))
            up,down=split(y,Q(1,2))
            mid=Q(a+b,2)
            stack.extend([(a,mid,left,up),(mid,b,right,down)])
        else:
            hi=max(hi,max(y))
            spans.append((a,b,max(y)))
    spans=[(a,b) for a,b,m in spans if m>=lo]
    return [math.floor(lo),math.ceil(hi)],[math.floor(1000*min(a for a,b in spans)/T),math.ceil(1000*max(b for a,b in spans)/T)]
def process(folder,name,dest):
    with open(folder/(name+'.cpp')) as c,open(folder/(name+'.pyout')) as p:
        records=list(merge(c,p))
    with open(dest/(name+'.bounds'),'w') as f:
        for record in records:print(*record,file=f)
    curves=[(r[0],r[1],r[5:13],r[13:]) for r in records]
    points={t:next(( [x[-1],y[-1]] for a,b,x,y in curves if b==t*T),None) for t in ref}
    check(all(points.values()),'CHECKPOINT')
    span,window=peak(curves)
    root='-'.join(name.split('-')[:2])
    qlo,qhi=map(Q,struct.unpack('<dd',Path('results',root+'.init').read_bytes()[:16]))
    k=[math.floor(B/qhi),math.ceil(B/qlo)]
    info=dict(k=k,power=points,peak=span,time_ms=window,pieces=len(records),budget=records[-1][2],parity=records[-1][3:5])
    print(name,info,flush=True)
    return info,curves
def family(c,d,dest):
    def restrict(curves,u,v,index):
        while curves[0][1]<=u:curves.pop(0)
        a,b,x,y=curves[0]
        p=(x,y)[index]
        if a<u:p=split(p,Q(u-a,b-a))[1]
        if b>v:p=split(p,Q(v-u,b-u))[0]
        return p
    cuts=sorted({b for a,b,x,y in c+d}|{0})
    curves=[]
    with open(dest/'family.bounds','w') as f:
        for a,b in zip(cuts,cuts[1:]):
            x=list(map(math.floor,restrict(c,a,b,0)))
            y=list(map(math.ceil,restrict(d,a,b,1)))
            curves.append((a,b,x,y))
            print(a,b,*x,*y,file=f)
    return max(j-i for a,b,x,y in curves for i,j in zip(x,y))
def subtract(a,b):return [a[0]-b[1],a[1]-b[0]]
def conclusions(data):
    a,b,c,d,e,f,g,h=[data[j] for j in cases]
    for t,target in ref.items():
        limit=10 if t==5 else 6
        lo,hi=e['power'][t]
        check((1000-limit)*S*target<=1500000*lo<=1500000*hi<=(1000+limit)*S*target,'ANTS_'+str(t))
    check(999160000000<=e['k'][0]<=e['k'][1]<=1000160000000,'K_GATE')
    check(e['peak'][1]-f['peak'][0]<S//100,'OLD_WIDTH')
    inc=subtract(e['peak'],c['peak'])
    first=subtract(d['peak'],c['peak'])
    rod=subtract(e['peak'],d['peak'])
    check(inc[0]>0 and first[0]>0 and rod[0]>0,'CUSP')
    check(g['peak'][1]<e['peak'][0] and e['peak'][1]<h['peak'][0],'FAMILY')
    for t in ref:
        check(a['power'][t][0]>0 and b['power'][t][0]>0,'LADDER')
    return dict(total=inc,diffusion_first=first,overlap_second=rod,
                overlap_first=[0,0],diffusion_second=inc,
                overlap_share_ppm=[10**6*rod[0]//inc[1],math.ceil(Q(10**6*rod[1],inc[0]))],
                peak_family=[g['peak'][0],h['peak'][1]],original=[f['peak'][0],e['peak'][1]])
def main(src,dest):
    data={};allcurves={}
    for name in cases:data[name],allcurves[name]=process(src,name,dest)
    data['effects']=conclusions(data)
    data['effects']['max_width']=family(allcurves[cases[-2]],allcurves[cases[-1]],dest)
    print(data['effects'])
    (dest/'summary.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
