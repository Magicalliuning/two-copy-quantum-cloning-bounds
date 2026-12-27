"""Two asymmetric controlled maps, G=Tr_test(P). Finite SDP for analysis."""
import numpy as np, scipy.sparse as sp, clarabel as cb
import sys
g=4/(5.197042499290087-1)
def H(a,b):
    return (np.outer(a,b)+np.outer(b,a))/2
def mat(a):
    return np.outer(a,a)
def pvec(X):
    i,j=np.tril_indices(X.shape[-1])
    return X[...,i,j]*np.where(i==j,1,np.sqrt(2))
def make_basis(d):
    i,j=np.tril_indices(d)
    R=np.zeros((len(i),d,d))
    r=np.arange(len(i));R[r,i,j]=R[r,j,i]=1.
    return R
def resh(Y):
    return Y.reshape(-1,3,3,3,3).swapaxes(2,3).reshape(-1,9,9)
def sym(Y):
    return (Y+Y.transpose(0,2,1))/2
def embed(z,i):
    return np.r_[z,np.zeros(9)] if i==0 else np.r_[np.zeros(9),z]
def basis():
    q=np.eye(9)
    B=[q[0],q[4],q[8],q[1]+q[3],q[2]+q[6],q[5]+q[7]]
    Z=[q[1]-q[3],q[2]-q[6],q[5]-q[7]]
    sh=np.array([embed(z,i) for i in range(2) for z in B])
    # normalized isometries: D0+P1+N1=D1+P0+N0, eliminate D0
    a=np.array([1,-1,-1,0,0,0,-1,1,1,0,0,0],float)
    sh=sh[1:]-a[1:,None]*sh[0]
    skew=np.array([embed(z,i) for i in range(2) for z in Z])
    return np.array(B),np.array(Z),sh,skew
def objectives():
    q=np.eye(18)
    p=q[0]+q[13]+q[17]
    # equivalent to p=(D0+P0+N0+D1+P1+N1)/2
    q0=(q[13]+q[17]-q[14]-q[16])/2
    q1=(q[4]+q[8]-q[5]-q[7])/2
    v=q[0]+q[4]+q[1]+q[3]+q[9]+q[13]+q[10]+q[12]
    return p,q0,q1,v
def limits(lam,mu):
    p,a,b,v=objectives()
    a0=mu*(lam*H(p,a)-mat(a))-lam*H(a,b)
    a1=lam*(mu*H(p,b)-mat(b))-mu*H(a,b)
    a2=lam*mu*mat(p)-mu*H(p,a)-lam*H(p,b)
    # additional: G/weights <= I hence Gram cross positive for all combinations
    return [a0,a1,a2]
def solve(lam,mu,strict=0,tag=None,extra=0.):
    B,Z,sh,skew=basis();p,a,b,v=objectives()
    blocks=[(0,0,B),(0,0,Z),(1,1,B),(1,1,Z),(0,1,np.eye(9))]
    lens=[len(u)*(len(u)+1)//2 for i,j,u in blocks]
    n=1+sum(lens)+3
    Q=np.zeros((n+1,18,18))
    Q[0]=mat(p)
    Q[n]=-2*mat(p)+4*H(p,a+b)-4*mat(a+b)-g*H(p,v)-extra*H(p,v)/4
    Q[1:4]=-np.array(limits(lam,mu))
    mats=[];cones=[];k=4
    for (i,j,u),c in zip(blocks,lens):
        R=make_basis(len(u))
        T=np.zeros((n+1,len(u),len(u)))
        T[k:k+c]=R
        if strict:T[n]=-strict*np.eye(len(u))
        mats.append(pvec(T).T);cones.append(cb.PSDTriangleConeT(len(u)))
        Q[k:k+c,9*i:9*i+9,9*j:9*j+9]-=resh(u.T@R@u)
        k+=c
    Q=sym(Q)
    for u in [sh,skew]:
        D=u@Q@u.T
        if strict:D[n]-=strict*np.eye(len(u))
        mats.append(pvec(D).T);cones.append(cb.PSDTriangleConeT(len(u)))
    L=np.eye(n+1)[1:4];L[:,-1]=-strict
    mats.append(L);cones.append(cb.NonnegativeConeT(3))
    C=np.vstack(mats)
    ss=cb.DefaultSettings()
    ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-9;ss.max_iter=100
    prob=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],sp.csc_matrix(-C[:,:-1]),C[:,-1],cones,ss)
    sol=prob.solve();x=np.array(sol.x)
    print('lam,mu',lam,mu,sol.status,'max',x[0],'mult',x[1:4],flush=True)
    if isinstance(tag,str):np.savez('checks/sas_'+tag+'.npz',x=x,lam=lam,mu=mu)
    return x if tag is True else x[0]
if __name__=='__main__':
    for mu in [.0001,.002,.01,.02,.04,.06,.1,.15,.2,.28,.36,.45,.5]:
        solve(1-mu,mu)

