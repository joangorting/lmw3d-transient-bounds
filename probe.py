"""Non-certifying spatial diagnostic. Two-level preconditioner and backward Euler."""
from propose import grid, fractions, lu, sp, np
import sys
def probe(r,dt):
    L=40
    n,z,bank,M,F,G,w=grid(r,L)
    iv=np.repeat([1/12500000,1/250000],n)
    bet=np.array([.000247,.0013845,.001222,.0026455,.000832,.000169])
    decay=np.array([.0127,.0317,.115,.311,1.4,3.87])
    def operators(t):
        f=fractions(z,bank,t,5,3,3)
        loss=sp.diags(np.r_[.00055*f,.0038*f])-M
        prod=sp.bmat([[sp.diags(F-1e-9*f),sp.diags(G)],[None,sp.csc_matrix((n,n))]],format='csr')
        return loss.tocsr(),prod
    def line(q):return [(x,y) for x in range(1,11*q,2) for y in range(1,min(9*q,x+1),2)]
    ids={p:j for j,p in enumerate(line(r//2))}
    def left(x):return 2*(x//4)+1
    def right(x):return left(x)+(2 if x%4==3 else -2)
    U=sp.lil_matrix((len(line(r)),len(ids)))
    for i,(x,y) in enumerate(line(r)):
        for f,a in [(left,3),(right,1)]:
            for g,b in [(left,3),(right,1)]:
                key=tuple(sorted((abs(f(x)),abs(g(y))),reverse=True))
                if key in ids:U[i,ids[key]]+=a*b/16
    U=sp.kron(sp.eye(2*L),U,format='csr')
    R=(U.T@sp.diags(np.tile(w.astype(float),2))).tocsr()
    def prec(A):
        B=lu(R@A@U)
        inv=.71/A.diagonal()
        def smooth(rhs):
            x=inv*rhs
            x+=inv*(rhs-A@x)
            x+=U@B.solve(R@(rhs-A@x))
            for _ in range(2):x+=inv*(rhs-A@x)
            return x
        return sp.linalg.LinearOperator(A.shape,smooth)
    def solve(A,rhs,x,tol):
        y,info=sp.linalg.gmres(A,rhs,x0=x,M=P,rtol=tol,atol=0)
        if info:raise ValueError(info)
        return y
    loss,prod=operators(0)
    A=loss-.998*prod
    P=prec(A)
    x=np.ones(2*n)
    for it in range(25):
        y=solve(A,prod@x,x,1e-10)
        scale=max(y)
        y/=scale
        q=.998+1/scale
        if max(abs(x-y))<1e-10:break
        x=y
    else: raise ValueError('inverse iteration')
    print(r,'k',f'{1/q:.7f}',flush=True)
    init=(prod@x)[:n]@w
    C=np.tile(q*(prod@x)[:n],(6,1))
    b=1/(1+dt*decay)
    for j in range(1,round(60/dt)+1):
        loss,prod=operators(j*dt)
        A=loss+sp.diags(iv/dt)-(1-bet@b)*q*prod
        if j%20==1:P=prec(A)
        rhs=x*iv/dt
        rhs[:n]+=(bet*b)@C
        x=solve(A,rhs,x,2e-9)
        src=(prod@x)[:n]
        C=b[:,None]*C+(1-b[:,None])*q*src
        if (j*dt)%10==0:print(r,'t',int(j*dt),'P',f'{src@w/init:.6f}',flush=True)
if __name__=='__main__':
    probe(int(sys.argv[1]),.5)
