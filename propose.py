"""Untrusted collocation witness generator. Run from package root."""
import sys, time, math, struct
import numpy as np
from scipy import sparse as sp
from scipy.special import roots_jacobi
from scipy.sparse.linalg import splu
from fractions import Fraction as Q
T=2394000000 # divisible by 57,63,3,800
def lu(A):
    return splu(A.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,options=dict(SymmetricMode=True))
def grid(R,L):
    h=20/R
    dz=200//L
    def key(z,x,y): return z,max(abs(x),abs(y)),min(abs(x),abs(y))
    def assembly(a):return (a+R)//(2*R)
    cells=[(z,x,y) for z in range(L) for x in range(1-R%2,11*R,2)
           for y in range(1-R%2,min(x+1,9*R),2)]
    ids={c:i for i,c in enumerate(cells)}
    z,x,y=np.array(cells).T
    a,b=assembly(x),assembly(y)
    m=np.where((z*dz<20)|(z*dz>=180)|(a>=5)|(a+b>=8),3,np.where((a>=4)|(a+b>=6),2,0))
    column=np.where((a==3)&(b==0),1,np.where((a==b)&((a==0)|(a==2)),2,0))
    # Smith A4-13. Fixed composition 2 above the core, moving overlap only in it.
    bank=np.where(m==0,column,0)
    m[(z*dz>=180)&(column!=0)]=1
    table=np.loadtxt('smith.tsv',max_rows=4)[:,1:]
    D,E,A,B,F,G,S=table[m].T
    n=len(z)
    ops=[]
    for diff,loss in [(D,A+S),(E,B.copy())]:
        op=sp.csc_matrix((n,n))
        for dx,dy,ds,w in [(2,0,0,h),(0,2,0,h),(0,0,1,dz)]:
            for s in (-1,1):
                j=np.array([ids.get(key(k+s*ds,u+s*dx,v+s*dy),-1) for k,u,v in cells])
                i=np.flatnonzero(j>=0)
                c=2/w**2/(1/diff[i]+1/diff[j[i]])
                op+=sp.csc_matrix((c,(i,j[i])),shape=(n,n))
                loss[i]+=c
                loss[j<0]+=2*diff[j<0]/w**2
        ops.append(op-sp.diags(loss))
    M=sp.bmat([[ops[0],None],[sp.diags(S),ops[1]]],format='csc')
    w=np.where(x==0,1,np.where((x==y)|(y==0),4,8))
    return n,z*dz,bank,M,F,G,w
def fractions(z,bank,t,H,u,v):
    travel=np.where(bank==1,100+min(80,u*t),180-min(120,max(0,t-7.5)*v))
    return np.clip(((z//H+1)*H-travel)/H,0,1)*(bank>0)
def critical(mesh):
    n,z,bank,M,F,G,w=mesh
    f=fractions(z,bank,0,20,3,3)
    loss=sp.diags(np.r_[.00055*f,.0038*f])-M
    prod=sp.bmat([[sp.diags(F-1e-9*f),sp.diags(G)],[None,sp.csc_matrix((n,n))]],format='csc')
    a=np.flatnonzero(z<100)[-np.count_nonzero(z==0)]
    mask=np.arange(2*n)!=a
    q=.995
    x=np.ones(2*n)
    for it in range(13):
        b=prod@x
        mat=loss-q*prod
        J=sp.hstack([mat[:,mask],sp.csc_matrix(-b[:,None])])
        d=splu(J.tocsc(),permc_spec='COLAMD').solve(-(mat@x))
        x[mask]+=d[:-1]
        q+=d[-1]
        if np.max(abs(d))<1e-11:break
    if min(x)<=0 or np.max(abs((loss-q*prod)@x))>1e-12: raise ValueError('Newton')
    return q,x,a,loss,prod
def init(R,L,path):
    mesh=grid(R,L)
    n=mesh[0]
    q,x,a,loss,prod=critical(mesh)
    print(R,L,n,a,1/q,flush=True)
    mask=np.arange(2*n)!=a
    data=[np.array([q-2e-12,q+2e-12]),x]
    for p in data[0]:
        A=loss-p*prod
        B=A[mask,:].tocsc()
        solver=lu(B[:,mask])
        rhs=-B[:,[a]].toarray().ravel()
        for sign in (-1,1):
            y=x.copy()
            y[mask]=solver.solve(rhs+sign*3e-14*(loss.diagonal()*x)[mask])
            data.append(y)
            print(p,sign,(A@y)[a],np.max(abs(y/x-1)),flush=True)
    np.concatenate(data).astype('<f8').tofile(path)
if __name__=='__main__' and sys.argv[1]=='init':
    init(int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
    sys.exit()
def timeline(H,u,v):
    times={i*T for i in [0,5,10,20,30,40,50,60]}
    for i in range(0,81,H):times.add(int(i*T/u))
    for i in range(0,121,H):times.add(int(7.5*T)+int(i*T/v))
    t=0
    for end in sorted(times)[1:]:
        step=round(T*3e-6)
        while end>t:
            if step>=T*.22:step=math.ceil((end-t)/math.ceil((end-t)/(.22*T)))
            dt=min(step,end-t)
            if end-t<1.25*step:dt=end-t
            yield t,t+dt
            t+=dt
            step=round(2.6*step)
def solve(R,L,H,mode):
    n,z,bank,M,F,G,w=grid(R,L)
    par=np.fromfile(f'results/{R}-{L}.init')
    q=par[:2].mean()
    x=par[2:2+2*n].copy()
    speed={'nom':(3,3),'bar':(Q(800,267),3),'low':(Q(57,20),Q(63,20)),'high':(Q(63,20),Q(57,20))}
    u,v=speed[mode]
    f=lambda t: fractions(z,bank,t,H,float(u),float(v))
    b=np.array([.000247,.0013845,.001222,.0026455,.000832,.000169])
    l=np.array([.0127,.0317,.115,.311,1.4,3.87])
    V=np.repeat([1/12500000,1/250000],n)
    P=q*((F-1e-9*f(0))*x[:n]+G*x[n:])
    norm=P@w
    C=np.tile(P,(6,1))
    out=sys.stdout.buffer
    out.write(struct.pack('<4i',R,L,H,list(speed).index(mode)))
    out.write(x.tobytes()+C.tobytes())
    d=6
    c=np.r_[(1+roots_jacobi(d-1,1,0)[0])/2,1.]
    def basis(k):return np.array([math.comb(k,j)*c**j*(1-c)**(k-j) for j in range(k+1)]).T
    lift=np.linalg.inv(basis(d)[:,1:])
    D=d*basis(d-1)@(np.eye(d)-np.eye(d,k=-1))@lift
    cache={}
    start=time.time()
    for count,(a,e) in enumerate(timeline(H,u,v)):
        h=(e-a)/T
        r=f(a/T)+c[:,None]*(f(e/T)-f(a/T))
        loss=np.hstack([.00055*r,.0038*r])
        f1=q*(F-1e-9*r)
        f2=q*G
        # exact elimination of delayed blocks at the stage nodes
        W=np.linalg.inv(D[None,:,:]/(h*l[:,None,None])+np.eye(d))
        K=(1-sum(b))*np.eye(d)+np.einsum('j,jkl->kl',b,W)
        src=f1*x[:n]+f2*x[n:]
        Z=np.einsum('jkl,jln->jkn',W,src-C[:,None,:])
        rhs=M@x-loss*x
        rhs[:,:n]+=(1-sum(b))*src+b@C+np.einsum('j,jkn->kn',b,Z)
        bucket=0 if h>=.002 else max(1,round(math.log(.004/h,5)))
        if bucket not in cache or (bucket==0 and a/T-cache[bucket][0]>4):
            rho=5/(.035 if bucket==0 else .004/5**bucket)
            rect=sp.bmat([[sp.diags(F),sp.diags(G)],[None,sp.csc_matrix((n,n))]])
            cache[bucket]=(a/T,lu(sp.diags(rho*V+loss[0])-M-q*(1-b.sum()+b@(l/(rho+l)))*rect))
        solver=cache[bucket][1]
        def op(y):
            y=solver.solve(y.reshape(d,2*n).T).T
            ret=D@y*(V/h)-(M@y.T).T+loss*y
            ret[:,:n]-=K@(f1*y[:,:n]+f2*y[:,n:])
            return ret.ravel()
        mat=sp.linalg.LinearOperator((2*n*d,)*2,matvec=op,dtype=float)
        it=[]
        val,info=sp.linalg.gmres(mat,rhs.ravel(),atol=2e-15,rtol=3e-13,restart=40,maxiter=4,callback=it.append,callback_type='pr_norm')
        if info:raise ValueError(('solve',count,info,it[-1]))
        dx=solver.solve(val.reshape(d,2*n).T).T
        Z+=np.einsum('jkl,ln->jkn',W,f1*dx[:,:n]+f2*dx[:,n:])
        dy=np.hstack([dx,Z.transpose(1,0,2).reshape(d,6*n)])
        coeff=lift@dy
        coeff[-1]=dy[-1]
        coeff+=np.r_[x,C.ravel()]
        out.write(struct.pack('<q',e))
        out.write(coeff.tobytes())
        x=coeff[-1,:2*n]
        C=coeff[-1,2*n:].reshape(6,n)
        if count%10==0 or e%(5*T)==0:
            print(count,e/T,((f1[-1]*x[:n]+f2*x[n:])@w)/norm,len(it),round(time.time()-start,2),file=sys.stderr,flush=True)
if __name__=='__main__':solve(*map(int,sys.argv[1:4]),sys.argv[4])
