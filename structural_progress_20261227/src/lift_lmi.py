from lift_uniform import *
from control_dual import sdp
from pathlib import Path
import json
def optimize(P,name):
    n=len(P);m=n//2;size=n*(n+1)//2;ij=np.tril_indices(n);I=np.eye(n)
    def mat(x):
        z=np.zeros_like(I);z[ij]=x
        return z+np.tril(z,-1).T
    R=np.eye(n)-2*P
    bl=lambda v:v.reshape(2,m,2,m).transpose(0,2,1,3)
    T,F,H=map(bl,(R,P,I-P))
    qr=symbasis(m)
    Rop=sum(np.kron(T[i,j],T[j,i]) for i in (0,1) for j in (0,1))
    def cons(x):
        V=mat(x[:size]);U=4*I-phi(V);L=mat(x[size:2*size]);K=mat(x[2*size:-1])
        Q,W=bl(L),bl(K)
        v=sum(np.kron(F[i,j],Q[i,j])+np.kron(H[i,j],W[i,j]) for i in (0,1) for j in (0,1))
        M=qr.T@(Rop+2*G*v)@qr
        return [np.block([[V,I],[I,K]]),np.block([[U,I],[I,L]]),x[-1]*np.eye(len(M))-M]
    z=sdp(cons,3*size+1,np.r_[np.zeros(3*size),1.])
    V=mat(z[:size])
    for den in [10,100,1000,10000,100000]:
        W=np.round(V*den)/den;U=4*I-phi(W)
        if min(np.linalg.eigvalsh(U)[0],np.linalg.eigvalsh(W)[0])<=0:continue
        val,allv=Ldual(P,U,W)
        print(name,den,val,allv)
        if val<5.195:
            Path('checks/lmi_'+name+'.json').write_text(json.dumps(dict(den=den,V_num=np.rint(W*den).astype(int).tolist()),indent=1)+'\n')
            break
optimize(P,'original');optimize(np.eye(8)-P,'opposite')
