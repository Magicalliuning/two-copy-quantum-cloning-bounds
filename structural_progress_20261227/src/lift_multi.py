"""Search a simultaneous dual for the signed compression and its complement, including off-diagonal state blocks."""
import numpy as np,json
from reduced import input_signed,phi,G
from pathlib import Path
from control_dual import sdp
_,P,_=input_signed()
n=8;m=4;k=n*(n+1)//2;I=np.eye(n)
idx=np.tril_indices(n)
def mat(v):
    z=np.zeros_like(I);z[idx]=v
    return z+np.tril(z,-1).T
def bl(t):
    return t.reshape(2,m,2,m).transpose(0,2,1,3)
O=np.eye(16).reshape(4,4,16).swapaxes(0,1).reshape(16,16)
def terms(a,b):
    A=bl(I-2*a[0]);B=bl(I-2*b[0]);F=bl(a[0]);H=bl(I-a[0]);Q=bl(b[1]);W=bl(b[2])
    r=sum(np.kron(A[i,j],B[j,i]) for i in (0,1) for j in (0,1))
    v=sum(np.kron(F[i,j],Q[i,j])+np.kron(H[i,j],W[i,j]) for i in (0,1) for j in (0,1))
    return r+2*G*v
def blocks(Y):
    return [(terms(a,b)+O@terms(b,a)@O)/2 for i,a in enumerate(Y) for b in Y[i:]]
def cons(x):
    Y=[]; out=[]
    for j,f in enumerate([P,I-P]):
        z=x[3*j*k:3*j*k+3*k]
        V=mat(z[:k]);U=4*I-phi(V);L=mat(z[k:2*k]);K=mat(z[2*k:])
        out.extend([np.block([[V,I],[I,K]]),np.block([[U,I],[I,L]])])
        Y.append([f,L,K])
    return out+[x[-1]*np.eye(m*m)-b for b in blocks(Y)]
if __name__=='__main__':
    z=sdp(cons,6*k+1,np.r_[np.zeros(6*k),1.])
    for den in [10,100,1000,10000]:
        Y=[];Vs=[]
        for j,f in enumerate([P,I-P]):
            W=np.round(mat(z[3*j*k:(3*j+1)*k])*den)/den;U=4*I-phi(W)
            if min(np.linalg.eigvalsh(U)[0],np.linalg.eigvalsh(W)[0])<=0:break
            Vs.append(np.rint(W*den).astype(int).tolist());Y.append([f,np.linalg.inv(U),np.linalg.inv(W)])
        if len(Y)<2:continue
        lam=[np.linalg.eigvalsh(L)[-1] for L in blocks(Y)]
        lip=[np.linalg.norm(Q-W,ord=2) for _,Q,W in Y]
        print('den',den,'eigen',lam,'lipschitz',lip,flush=True)
        if max(lam)<5.196:
            Path('checks/multi_'+str(den)+'.json').write_text(json.dumps(dict(den=den,V_num=Vs),indent=1)+'\n')
