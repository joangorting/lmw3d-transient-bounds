"""Independent verifier. Exact static inequalities, binary64 interval dynamics."""
import sys, struct, os, math
from fractions import Fraction as Q
import numpy as np
from flint import fmpq, arb, ctx
from scipy.sparse import csr_matrix

def require(test,tag):
    if not test: raise ValueError(tag)

T=2394000000
def read(n):
    s=sys.stdin.buffer.read(n)
    require(len(s)==n,'TRUNCATED')
    return s
def dyad(x): return fmpq(*float(x).as_integer_ratio())
def check(case,initial):
    R,L,H,mode=struct.unpack('<4i',read(16))
    require(R in (1,2,4) and L in (10,40) and H in (5,20) and H>=200//L and 0<=mode<4,'HEADER')
    require(case==f'{R}-{L}-{H}-'+['nom','bar','low','high'][mode],'CASE')
    u,v=[(Q(3),Q(3)),(Q(800,267),Q(3)),(Q(57,20),Q(63,20)),(Q(63,20),Q(57,20))][mode]
    grid={Q(t) for t in (0,5,10,20,30,40,50,60)}
    grid.update(j/u for j in range(0,81,H))
    grid.update(Q(15,2)+j/v for j in range(0,121,H))
    ends=sorted(t*T for t in grid if t)
    require(all(t.denominator==1 for t in ends),'KNOT')
    params={}
    for line in open('smith.tsv'):
        if line.startswith('#'):continue
        name,*values=line.split()
        params[name]=[fmpq(*Q(s).as_integer_ratio()) for s in values]
    props=[params[str(i)] for i in range(1,5)]
    require(props[1][:2]==props[0][:2] and props[1][5:]==props[0][5:] and
            props[1][4]<=props[0][4] and all(props[1][j]>=props[0][j] for j in (2,3)),'ORDER')
    lam=params['lambda']
    beta=params['beta']
    prompt=1-sum(beta)
    require(prompt>0 and all(x>0 for x in beta+lam),'KINETICS')
    # Nonnegative half-grid, with reflection through the origin and exchange.
    mid=11*R//2
    reps=[(k,i,j) for k in range(L) for i in range(mid,11*R)
          for j in range(mid,min(10*R,i+1))]
    address={p:i for i,p in enumerate(reps)}
    n=len(reps)
    def orbit(k,i,j):
        a,b=sorted([max(x,11*R-1-x) for x in (i,j)])
        return address.get((k,b,a))
    weights=np.zeros(n,dtype=int)
    for k in range(L):
        for i in range(11*R):
            for j in range(11*R):
                index=orbit(k,i,j)
                if index is not None: weights[index]+=1
    require(weights.sum()==117*R*R*L and np.min(weights)>0,'ORBIT')
    dz=200//L
    mat=[];rods=[];top=[]
    for k,i,j in reps:
        a=i//R-5;b=j//R-5
        # outermost allowed short index at each long index
        fuel=(20<=k*dz<180 and b<=[4,4,4,4,3,-1][a])
        m=3 if not fuel else (0 if b<=[3,3,3,2,-1,-1][a] else 2)
        column={(3,0):1,(0,0):2,(2,2):2}.get((a,b),0)
        mat.append(1 if k*dz>=180 and column else m)
        rods.append(column if fuel else 0)
        top.append((k*dz//H+1)*H)
    parked=sum(int(w) for w,m in zip(weights,mat) if m==1)
    require(parked==9*R*R*(20//dz),'PARKED')
    base=[props[m] for m in mat]
    frac0=[int(r==1 and h>100) for r,h in zip(rods,top)]
    static=[props[1] if f else p for f,p in zip(frac0,base)]
    anchor=address[L//2-1,mid,mid]
    require(os.path.getsize(initial)==8*(2+10*n),"INIT_SIZE")
    data=np.fromfile(initial,'<f8')
    require(len(data)==2+10*n and np.all(np.isfinite(data)),'INIT_SIZE')
    lo,hi=map(dyad,data[:2])
    require(fmpq(98,100)<lo<hi<fmpq(101,100),'Q')
    ctx.prec=120
    require(arb(1)/arb(hi)>0 and arb(1)/arb(lo)<2,'ARB')
    y=np.empty((7,8,n))
    y[0]=np.frombuffer(read(64*n),'<f8').reshape(8,n)
    require(np.array_equal(y[0,:2].ravel(),data[2:2+2*n]),'INITIAL')
    rows=[];diag=[]
    for g in range(2):
        for i,(k,x,z) in enumerate(reps):
            row=[]
            d=base[i][2+g]+(0 if g else base[i][6])
            if g:row.append((i,base[i][6]))
            for s in [-1,1]:
                for j,h in [(orbit(k+s,x,z),dz),(orbit(k,x+s,z),20//R),(orbit(k,x,z+s),20//R)]:
                    a=base[i][g]
                    if j is None: c=2*a/(h*h)
                    else:
                        c=2/(1/a+1/base[j][g])/(h*h)
                        row.append((j+g*n,c))
                    d+=c
            rows.append(row);diag.append(d)
    for which,raw in enumerate(data[2+2*n:].reshape(4,-1)):
        require(raw[anchor]==1,'ANCHOR')
        require(raw.min()>1e-14,'STATIC_POS')
        w=list(map(dyad,raw))
        q=lo if which<2 else hi
        for i,p in enumerate(static):
            src=q*(p[4]*w[i]+p[5]*w[n+i])
            for g,j in enumerate((i,i+n)):
                value=(diag[j]+p[g+2]-base[i][g+2])*w[j]-sum(c*w[h] for h,c in rows[j])
                if not g:value-=src
                require(value>0 if (which<2 if j==anchor else which%2) else value<0,'STATIC_SIGN')
            if which in [0,3]:
                for g,t in enumerate([w[i],w[i+n]]+[src]*6):
                    a0=dyad(y[0,g,i])
                    require(abs(t-a0)*50000000<=a0,'INIT_GAP')
    # Positive dot products. Analytic outward radii are derived in PROOF.md.
    def floats(arr):return np.array([float(x) for x in arr])
    def column(j):return floats([p[j] for p in base])
    rowids,colids,vals=zip(*((i,j,float(c)) for i,row in enumerate(rows) for j,c in row))
    gain=csr_matrix((vals,(rowids,colids)),shape=(2*n,2*n))
    diag=floats(diag).reshape(2,n)
    A=floats(beta);B=floats(lam)[:,None]
    F=column(4);G=column(5)
    delta=float(props[0][4]-props[1][4])
    dif=floats([props[1][j]-props[0][j] for j in (2,3)])[:,None]
    speed=floats(params['speed'])[:,None]
    active=F>0
    rods=np.array(rods)
    top=np.array(top)
    def overlap(t):
        result=np.zeros(n)
        for bank,tip in [(1,100+min(80,u*t/T)),(2,180-min(120,v*max(Q(0),Q(t,T)-Q(15,2))))]:
            for height in range(20+H,181,H):
                result[(rods==bank)&(top==height)]=float(max(0,min(1,(height-tip)/Q(H))))
        return result
    def prod(y,f):return (F-delta*f)*y[...,0,:]+G*y[...,1,:]
    fa=overlap(0)
    norm=np.sum(weights*prod(y[0],fa))
    qmin,qmax=float(lo),float(hi)
    total=0
    a=0
    while ends:
        end=struct.unpack('<q',read(8))[0]
        require(a<end<=ends[0],'TIME')
        if end==ends[0]:ends.pop(0)
        y[1:]=np.frombuffer(read(384*n),'<f8').reshape(6,8,n)
        require(np.isfinite(y).all() and y.min()>=0 and y.max()<100,'VALUE')
        require(not y[:,2:,~active].any(),'INERT')
        floor=y.min(axis=0)
        floor[2:,~active]=1
        require(np.all(y.max(axis=0)<=2*floor),"OSCILLATION")
        require(floor.min()>1e-16,'CONTROL')
        fb=overlap(end)
        h=(end-a)/T
        face=(gain@y[:,:2].reshape(7,2*n).T).T.reshape(7,2,n)
        delay=np.einsum('j,kjn->kn',A,y[:,2:])
        diff=np.diff(y,axis=0)
        derivative=np.zeros_like(y)
        derivative[1:]=np.arange(1,7)[:,None,None]*diff
        derivative[:-1]+=np.arange(6,0,-1)[:,None,None]*diff
        # Bound both signs of (h*A*y - derivative) using interval endpoints.
        bounds=np.zeros((2,8,8,n))
        power=np.zeros(8)
        for offset,f in enumerate((fa,fb)):
            birth=prod(y,f)
            weight=(np.arange(7,0,-1) if offset==0 else np.arange(1,8))/7
            power[offset:offset+7]+=weight*np.sum(weights*birth,axis=1)
            sink=np.empty_like(y)
            sink[:,:2]=(h*speed)*(diag+dif*f)*y[:,:2]
            sink[:,2:]=(h*B)*y[:,2:]
            for sign,q in enumerate((qmin,qmax)):
                plus=np.empty_like(y)
                plus[:,:2]=face
                plus[:,0]+=delay+float(prompt)*q*birth
                plus[:,:2]*=h*speed
                plus[:,2:]=(h*B)*q*birth[:,None,:]
                center=(plus-sink)-derivative
                radius=(plus+sink+abs(derivative)+y)*2**-46
                bounds[sign,offset:offset+7]+=weight[:,None,None]*(center+(radius if sign else -radius))
        # Last blend can cancel. Its roundoff is included in the radius above.
        eps=np.max(np.max(abs(bounds),axis=(0,1))/floor)
        cost=math.ceil(eps*1.000000000001*10**12)
        total+=cost
        require(total<10**9,'DEFECT')
        p=power/norm*10**10
        require(p.min()>0 and p.max()<10**12,'POWER')
        pairs=[v for t in p for v in (math.floor(t*(1-2**-37)),math.ceil(t*(1+2**-37)))]
        print(a,end,cost,*pairs)
        y[0]=y[-1]
        a=end;fa=fb
    require(not sys.stdin.buffer.read(1),'EXTRA')
    print('PASS',case,total,file=sys.stderr)

if __name__=='__main__':
    np.seterr(all='raise')
    check(*sys.argv[1:])
