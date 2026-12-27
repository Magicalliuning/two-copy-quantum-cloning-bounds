"""A six-spin physical-state relaxation when the transmission probability is
projective on one or both local supports. No other strategy model is used."""
import numpy as np
from numpy.linalg import norm,eigvalsh
from scipy.linalg import qr,null_space
import scipy.sparse as sp
import clarabel as cb
from itertools import permutations,product
from pathlib import Path
import sys
from full_space import S,G
I=np.eye(64,dtype=int)
def F(a,b):return I.reshape([2]*6+[64]).swapaxes(a,b).reshape(64,64)
def perm(p):
    return I.reshape([2]*6+[64]).transpose([0,1,2]+[i+3 for i in p]+[6]).reshape(64,64)
W=F(0,3)@F(1,4)@F(2,5)
A=I-F(0,1);B=I-F(3,4)
r=4*F(0,3)@F(1,2)@F(4,5)
v=A+B
m=(v-A@B)/2
D=W.argmax(axis=1)
def reverse(X):return X[D][:,D]
def forms(mode):
    res=[]
    for side in ([0] if mode in ('both','neither') else [0,1]):
        H=[I]
        if mode=='both' or (mode=='first' and not side):H.append(A)
        for k in [3,4,5]:
            C=2*F(0,k)-I
            for p in permutations(range(3)):
                L=C@perm(p)
                for P,Q in product(H,H):
                    U=P@L@Q;U=U+U.T
                    if mode in ('both','neither'):U=U+reverse(U)
                    elif side:U=reverse(U)
                    res.append(U)
    C=np.array(res)
    R=qr(C.reshape(len(C),-1).T,pivoting=True,mode='economic')
    count=np.sum(np.abs(np.diag(R[1]))>1e-6)
    return C[R[2][:count]],R[2][:count]
def pack(M):
    n=len(M[0]);i,j=np.tril_indices(n)
    return M[:,i,j].T*np.where(i==j,1.,np.sqrt(2))[:,None]
def subspaces(mode):
    inc=np.array([[int((i&j)==i and (i^j).bit_count()==1) for j in range(64)] for i in range(64)])
    out=[]
    for j in range(4):
        Z=I[:,[i for i in range(64) if i.bit_count()==3-j]]
        for sg in ([1,-1] if mode in ('both','neither') else [0]):
            R=inc@Z
            if sg:R=np.vstack([R,(W-sg*I)@Z])
            U=Z@null_space(R)
            if U.shape[1]:out.append(U)
    return out
def solve(mode,c=0):
    C,ii=forms(mode)
    H=r+G*v+c*m
    L=np.concatenate(([I],C,[H])).astype(float)
    Z=subspaces(mode)
    print('relax',mode,'c',c,'variables',len(C),'spaces',[u.shape[1] for u in Z],flush=True)
    assert max(np.max(abs(u.T@L@u-(u.T@L@u).transpose(0,2,1))) for u in Z)<1e-10
    R=np.vstack([pack(u.T@L@u) for u in Z]);R[abs(R)<1e-12]=0
    n=len(C)+1
    cs=[cb.PSDTriangleConeT(u.shape[1]) for u in Z]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-10;ss.max_iter=200
    pr=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],sp.csc_matrix(-R[:,:-1]),-R[:,-1],cs,ss)
    sol=pr.solve();x=np.array(sol.x);K=x[0]*I-H+np.einsum('a,aij->ij',x[1:],C)
    w=eigvalsh(K)
    print('target',mode,c,sol.status,x[0],'gap',x[0]-S,'minimum',w[0],'kernel',(w<1e-6).sum(),'xmax',max(abs(x[1:])),flush=True)
    print('small spectra',np.unique(np.round(w[:26],8)),flush=True)
    np.savez('checks/split_'+mode+'_'+str(round(c*1000))+'.npz',x=x,idx=ii,C=C,H=H,w=w)
    return x[0]
if __name__=='__main__':
    for arg in sys.argv[1:]:
        mode,_,c=arg.partition(':')
        solve(mode,float(c or 0))

