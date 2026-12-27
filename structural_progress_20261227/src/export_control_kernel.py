"""Produce Q[s] physical control multipliers by imposing exact nullspaces.
Discovery-only script. The final checker is independent of this parametrization.
"""
from control_kernel import *
from fractions import Fraction as Rat
from exact_cubic import zero,one,add,sub,by_s,times,mul,total,s as root,k as ratio,g4
import json
from pathlib import Path
K=2/S;w0=np.pi/(2*np.log(S/2))
def orth(sign):
    p0=t if sign>0 else tm
    return np.eye(9)[1:]-p0[1:,None]*D[None,:]
def eq(x,sc,k0,gamma):
    l,p0,q0,p1,q1=unpack(np.r_[sc,x],[1])
    h=D+P+T;n=N;d=q[6]+q[7]
    z=[p0@(h+k0*n),q0@n,(p1@(h+1j*k0*n)).real,(p1@(h+1j*k0*n)).imag,(q1@n).real,(q1@n).imag]
    for sg in (1,-1):
        tD=D+sg*J;E=-np.outer(tD,tD)-resh(p0+sg*q0)
        if sg==1:
            ell=l.reshape(3,3,3,3).trace(axis1=0,axis2=2).ravel();ff=gamma*h+ell
            E+=sc/2*np.outer(t,t)-(np.outer(t,ff)+np.outer(ff,t))/2
        L1=l if sg==1 else sgn@l@sgn
        L2=flip@L1@flip
        M1=-resh(p1+sg*q1)
        R0=E+(L1+L2)/2+M1.real
        R1=E+sc/4*L1+k0/2*L2+M1.imag
        z.extend([(B if sg==1 else C)@R0@h,orth(sg)@R1@d,np.array([d@(L1-k0*k0*L2)@d])])
        if sg>0:z.append(B@R0@n)
    return np.concatenate(z)
def masks():
    X0=np.vstack([np.zeros(189),np.eye(189)])
    def evals(s,k,g):
        a=np.array([eq(x,s,k,g) for x in X0])
        return np.column_stack([(a[1:]-a[0]).T,-a[0]])
    a=evals(0,0,0);u=evals(0,1,0);v=evals(0,-1,0)
    mats=[a,(u-v)/2,(u+v)/2-a,evals(1,0,0)-a,evals(0,0,1)-a]
    terms=[one,ratio,mul(ratio,ratio),root,times(Rat(1,4),g4)]
    W=np.zeros((*a.shape,3),dtype=np.int64)
    for term,z in zip(terms,mats):
        k=np.rint(16*z).astype(np.int64);assert np.max(abs(k-16*z))<1e-11
        for i,r in enumerate(term):
            if not r:continue
            y=k*r.numerator;assert np.all(y%r.denominator==0)
            W[:,:,i]+=y//r.denominator
    assert np.max(abs(W@np.array([1,S,S*S])/16-evals(S,K,G)))<1e-10
    return W
def inv(x):
    a,b,c=x;d,e,f=by_s(x);h,i,j=by_s(by_s(x))
    adj=(e*j-i*f,i*c-b*j,b*f-c*e)
    den=a*adj[0]+d*adj[1]+h*adj[2]
    u=times(Rat(1)/den,adj);assert mul(x,u)==one
    return u
def rational(W,anchor):
    a=W@np.array([1,S,S*S]);A=a[:,:-1];b=a[:,-1]
    rank=np.linalg.matrix_rank(A,tol=1e-8)
    rows=la.qr(A.T,pivoting=True)[2][:rank];cols=la.qr(A[rows],pivoting=True)[2][:rank]
    print('eq rank',rank,'cond',np.linalg.cond(A[rows][:,cols]),'residual',np.max(abs(A@anchor-b)),flush=True)
    x=anchor-la.lstsq(A[rows],(A@anchor-b)[rows])[0]
    print('projection',np.linalg.norm(x-anchor),'residual',np.max(abs(A@x-b)),flush=True)
    def q(v):return tuple(Rat(int(t)) for t in v)
    v1=[times(Rat(int(round(r*10**10)),10**10),one) for r in x]
    R0=[]
    for i in rows:
        use=[int(j) for j in np.flatnonzero(np.any(W[i,:-1],axis=1)) if j not in cols]
        B0=sub(q(W[i,-1]),total(mul(q(W[i,j]),v1[j]) for j in use))
        R0.append([q(W[i,j]) for j in cols]+[B0])
    for j in range(rank):
        h=next(i for i in range(j,rank) if R0[i][j]!=zero)
        R0[j],R0[h]=R0[h],R0[j]
        z=inv(R0[j][j]);R0[j][j:]=[mul(z,r) if r!=zero else zero for r in R0[j][j:]]
        for i in range(rank):
            if i==j or R0[i][j]==zero:continue
            y=R0[i][j]
            for k in range(j,rank+1):
                if R0[j][k]!=zero:R0[i][k]=sub(R0[i][k],mul(y,R0[j][k]))
    for j,t0 in enumerate(cols):v1[t0]=R0[j][-1]
    for v in W:
        inds=np.flatnonzero(np.any(v[:-1],axis=1))
        assert total(mul(q(v[j]),v1[j]) for j in inds)==q(v[-1])
    print('exact identities',len(W),flush=True)
    return v1
def physical(variables):
    names=['L','P0','Q0','P1r','P1i','Q1r','Q1i']
    def pack(x):
        A,B0,C0,D0,E0=unpack(x,[w0])
        return np.stack([A,B0,C0,D0.real,D0.imag,E0.real,E0.imag])
    design=np.array([pack(np.r_[S,q]) for q in np.eye(189)])
    assert np.max(abs(design-np.rint(design)))<1e-12
    out={}
    for idx,name in enumerate(names):
        def get(i,j):
            Z=design[:,idx,i,j]
            a=total(times(int(Z[l]),variables[l]) for l in np.flatnonzero(Z))
            return [str(c) for c in a]
        out[name]=[[get(i,j) for j in range(9)] for i in range(9)]
    return out
if __name__=='__main__':
    x=np.load('checks/ctrlphase_half.npz')['x']
    vals=rational(masks(),x[1:])
    js=physical(vals)
    Path('checks/control_kernel.json').write_text(json.dumps(js,separators=(',',':'))+'\n')
    y=np.r_[S,[sum(float(z)*S**i for i,z in enumerate(u)) for u in vals]]
    report(y)
    n,make,score=buildphase([w0])
    grid=np.linspace(0,12,120001);m=score(y,grid)
    use=(grid>.001)&(abs(grid-np.log(S/2))>.001)
    for i in range(2):
        print('adjusted minima',m[i].min(),'excluded neighborhoods',m[i,use].min(),'at',grid[use][m[i,use].argmin()])

