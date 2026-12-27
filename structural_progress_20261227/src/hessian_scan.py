"""Quadratic Taylor coefficient of s||X||^2-r_num-4 gamma v_num.
Right exponential coordinates on the group and unconstrained symmetric X.
"""
import numpy as np
from full_space import S,G
from adversary import cubic,signed_swap_rows
from scipy.linalg import eigh
def gen(n,sgn):
    for i in range(n):
        for j in range(i+(sgn==-1),n):
            mat=np.zeros((n,n),int);mat[i,j]=1
            if i!=j:mat[j,i]=sgn
            yield mat
def ops(m,A,X,imag=False):
    n=2*m
    R=A.T@signed_swap_rows(A)
    D=np.kron(np.eye(2),X)
    t=-1 if imag else 1
    def ptr(F):return F[:m,:m]+F[m:,m:]
    def JT(F):return F.reshape(2,m,2,m).swapaxes(1,3).reshape(n,n)
    def ip(F,H):return np.vdot(F,H).real
    Q=ptr(A)
    B=R@D;K=Q@X
    def quad(W,Y):
        M=np.kron(np.eye(2),Y)
        D1=R@W-W@R; D2=D1@W-W@D1
        B1=D1@D+R@M; B2=D2@D+2*D1@M
        T=ptr(A@W); Z=ptr(A@W@W)
        K1=T@X+Q@Y;K2=Z@X+2*T@Y
        return S*ip(Y,Y)-(ip(B1,JT(B1))+t*ip(B,JT(B2)))-G*(ip(K1,K1)+t*ip(K,K2))
    basis=[(w,np.zeros_like(X)) for w in gen(n,1 if imag else -1)]+[(np.zeros_like(A),y) for y in gen(m,1)]
    M=np.diag([quad(*p) for p in basis])
    for i,(W,Y) in enumerate(basis):
        for j,(V,Z) in enumerate(basis[:i]):
            M[i,j]=M[j,i]=(quad(W+V,Y+Z)-M[i,i]-M[j,j])/2
    return M,basis
def scan():
    for m in (4,):
        A,X=cubic(m);X/=X[0,0]
        for ic in [0,1]:
            H,_=ops(m,A,X,ic)
            w,Q=np.linalg.eigh(H)
            print('imag',ic,'dim',len(H),'negative',sum(w< -1e-9),'null',sum(abs(w)<1e-9),'eig',np.round(w,9),flush=True)
            np.save('data/hessian_'+str(ic)+'.npy',H)
if __name__=='__main__':scan()
