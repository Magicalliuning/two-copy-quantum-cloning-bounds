"""Construct physical column sets from scratch. No optimization modules."""
from adversary import joint,qr,rand,G as gamma
from numpy.linalg import norm
from pathlib import Path
import numpy as np,json
from itertools import product
rng=np.random.default_rng(552264)
C=json.loads(Path('checks/singlet.json').read_text())
def make_w(k,ic,branch,lam,mu):
    p=2*k
    if branch=='r1':
        z=qr(rand(rng,(p,1),ic))
        y=qr(rand(rng,(k,2),ic)).conj().T
        return np.hstack([n**.5*z@y[i:i+1] for i,n in enumerate((lam,mu))])
    if branch=='asym':
        Q=qr(rand(rng,(2*p,k),ic))
        W0,W1=np.vsplit(Q,2)
        return np.hstack([np.sqrt(lam)*W0,np.sqrt(mu)*W1])
    N=rand(rng,(p,2*k),ic);N/=np.linalg.norm(N,2)
    return N*(.64 if branch=='small' else 1.)
def run(k,ic,branch,lam,mu):
    W=make_w(k,ic,branch,lam,mu)
    W0,W1=np.hsplit(W,2);p=2*k
    M,N=np.linalg.eigh(np.eye(2*k)-W.conj().T@W)
    L=qr(rand(rng,(3*p,2*k),ic))@(N*np.sqrt(np.maximum(0,M)))@N.conj().T
    u,v,w=np.vsplit(L,3)
    A=np.vstack([u,(v+W)/np.sqrt(2),(v-W)/np.sqrt(2),w])
    dx=10**rng.uniform(-2,0,k);dx/=norm(dx)
    x=np.diag(dx)
    f,r,b=joint(A,x,der=False)
    K=(A[:2*p,:k]+A[2*p:,k:])/2
    m0=2*(b-norm(K@x@K.T)**2)
    err=[norm(A.conj().T@A-np.eye(2*k)),abs(norm(K@x)**2-b)]
    Qa=W0.conj().T@W0;Qb=W1.conj().T@W1;Q=Qa+Qb
    r0=2-4*np.trace(Q@x@x).real
    Z=[[F@x@G.T for G in [W0,W1]] for F in [W0,W1]]
    r1=r0+4*sum(np.vdot(Z[i][j],Z[j][i]).real for i,j in product(range(2),repeat=2))
    r2=r0+4*norm(W0@x@W0.T)**2+4*norm(W1@x@W1.T)**2+8*norm(W0@x@W1.T)**2
    r3=r0+4*np.trace(Q@x@Q@x).real
    err.extend([abs(r-r1),max(0,r1-r2,r2-r3,m0-2*(1-b))])
    if branch=='r1':err.append(abs(r1-r2))
    vals,U=np.linalg.eigh(Q)
    X=U.conj().T@x@U.conj()
    zz=[];b1=0.
    for j,q in enumerate(vals):
        y=U@X[:,j];t=norm(y)**2;y/=np.sqrt(t)
        z=(y.conj()@Q@y).real;vv=norm(K@y)**2
        b1+=t*vv
        err.append(max(0.,vv-(.75-z/4+np.sqrt(3*max(z*(2-z),0))/4)))
        if branch=='r1':err.append(max(0.,vv-(.75+.5*np.sqrt(max(z*(1-z),0)))))
        zz.append(t*(z-z*q))
    err.extend([abs(b-b1),abs(2-4*sum(zz)-r2)])
    AA=A.reshape(2,2,p,2,k)
    z0=np.zeros((p,k),A.dtype)
    T=[]
    for i in range(2):
        j=1-i
        T.append(np.stack([np.vstack((AA[i,i,:,i,:],AA[j,j,:,i,:])),np.vstack((AA[j,i,:,j,:],z0)),np.vstack((AA[i,j,:,j,:],z0))]))
    B=np.array([[np.sqrt(dx)[:,None]*(a.conj().T@b)*np.sqrt(dx) for a in S for b in S] for S in T]).reshape(18,-1)
    H=(B.conj()@B.T).real
    E=np.eye(18);pp=E[0]+E[13]+E[17]
    a=(E[13]+E[17]-E[14]-E[16])/2;bb=(E[4]+E[8]-E[5]-E[7])/2
    h=E[0]+E[4]+E[1]+E[3]+E[9]+E[13]+E[10]+E[12]
    extra=sum(norm(AA[1-i,1-i,:,i,:]@x)**2 for i in range(2))
    err.extend([abs(pp@H@h-4*b-extra),abs(pp@H@pp-1),abs(r3-2+4*(pp-a-bb)@H@(a+bb))])
    for i,j in [(0,0),(0,1),(1,1)]:
        y=np.stack([t@x@u.conj().T for t in T[i] for u in T[j]]).reshape(9,-1)
        gram=(y.conj()@y.T).real
        R=H[9*i:9*i+9,9*j:9*j+9].reshape(3,3,3,3).transpose(0,2,1,3).reshape(9,9)
        err.append(norm(gram-R))
    if branch in ('r1','asym') and mu<=.085:
        I=next(n for n in C['intervals'] if n['l']-1.e-9<=1000*mu<=n['r']+1.e-9)
        al=1-I['l']/1000;be=I['r']/1000
        for e in [a,bb,pp]:err.append(max(0.,-e@H@(pp-a/al-bb/be)))
    if branch in ('r1','small','asym'):assert f+m0/25<=5.195+1e-10
    return max(err)
if __name__=='__main__':
    out=[]
    for branch in ('r1','asym','small','free'):
        errs=[]
        for ix in range(48):
            mu=([0,.0001,.005,.02,.031,.041,.05,.060,.067,.073,.077,.082,.085,.09,.2,.5][ix//3]
                if branch=='r1' else rng.random()*.085)
            errs.append(run(2+ix%7,ix%2,branch,1-mu,mu))
        print(branch,len(errs),'max',max(errs),flush=True)
        out+=errs
    assert max(out)<1e-10
    print('PASS',len(out),'physical singlet cases, max residual',max(out))

