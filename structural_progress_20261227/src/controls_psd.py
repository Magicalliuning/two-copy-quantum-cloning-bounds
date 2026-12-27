"""Control-axis reduction: ordinary Hilbert-Schmidt inner products of two
3 by 3 block positive operators, and their two rectangular physical arrays.
No data or operator algebra from external sources.
"""
from control_dual import G,S,pack
from itertools import combinations_with_replacement
import numpy as np
import scipy.sparse as sp
import clarabel as cb
q=np.eye(9,dtype=int)
D,P,N=q[0],q[4],q[8]
T=q[1]+q[3];J=q[5]+q[7];F=q[2]+q[6]
Z=np.array([q[1]-q[3],q[2]-q[6],q[5]-q[7]])
B=np.array([D,P,N,T,F,J])
C=np.array([D+P,D+N,T,F,J])
blocks=[B,Z,C,Z]
sizes=[len(v) for v in blocks]
labels=[(h,i,j) for h,n in enumerate(sizes) for i,j in combinations_with_replacement(range(n),2)]
nvar=len(labels)
def resh(a):return a.reshape(3,3,3,3).swapaxes(1,2).reshape(9,9)
def build(x,g=G):
    mats=[np.zeros((t,t)) for t in sizes]
    for v,(h,i,j) in zip(x,labels):mats[h][i,j]=mats[h][j,i]=v
    X=[W.T@M@W for M,W in zip(mats,blocks)]
    U=X[0]+X[1];V=X[2]+X[3]
    HH=[resh(U+V),resh(U-V)] # factor of two for each physical Gram
    for a in HH:
        assert abs(B@a@Z.T).max()<1e-10
        mats+=[B@a@B.T,Z@a@Z.T]
    t=D+P+N
    f=(D+J)@U@(D+J)+(D-J)@V@(D-J)+g*t@U@(D+P+T)
    return mats,t@U@t,f
def solve():
    mm,L,f=zip(*(build(v) for v in np.eye(nvar)))
    A=np.array([np.concatenate(([L[i]],*[-pack(W) for W in mm[i]])) for i in range(nvar)]).T
    b=np.zeros(len(A));b[0]=2
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(W)) for W in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-11
    ss.max_iter=250
    solver=cb.DefaultSolver(sp.csc_matrix((nvar,nvar)),-np.array(f),sp.csc_matrix(A),b,cs,ss)
    sol=solver.solve()
    x=np.array(sol.x);mats,l,r=build(x)
    print(sol.status,'it',sol.iterations,'l',l,'r',r,'delta',r-S,'dual',2*sol.z[0])
    z=np.array(sol.z[1:]);t=0;out={}
    for a,M in enumerate(mats):
        u,v=np.tril_indices(len(M));V=np.zeros_like(M)
        V[u,v]=V[v,u]=z[t:t+len(u)]/np.where(u==v,1.,np.sqrt(2))
        t+=len(u)
        print(a,'primal',np.linalg.eigvalsh(M),'dual',np.linalg.eigvalsh(V))
        if a<4:print(M)
        out[f"p{a}"]=M;out[f"q{a}"]=V
    np.savez('checks/control_state.npz',x=x,**out)
if __name__=='__main__':
    np.set_printoptions(precision=8,suppress=True,linewidth=180)
    print('variables',nvar,'shapes',sizes,flush=True)
    solve()
