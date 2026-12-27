"""Find low-precision rational dual trials. This solver is NOT needed for verification."""
import numpy as np
import json
from reduced import input_signed,phi,kron,G,S
from control_dual import sdp
from pathlib import Path
def solve(P,X,name):
    n=len(P);I=np.eye(n);k=n*(n+1)//2
    D=kron(X);B=D@P@D;H=D@D-B
    ij=np.tril_indices(n)
    def M(x):
        z=np.zeros_like(I);z[ij]=x;z+=np.tril(z,-1).T
        return z
    def cfun(y):
        V=M(y[:k]);U=4*I-phi(V)
        L=M(y[k:2*k]);Z=M(y[2*k:])
        return [np.block([[U,I],[I,L]]),np.block([[V,I],[I,Z]])]
    def cf(B):return (B[ij]*np.where(ij[0]==ij[1],.5,1))
    c=np.r_[np.zeros(k),cf(B),cf(H)]
    sol=sdp(cfun,len(c),c)
    V=M(sol[:k]);U=4*I-phi(V)
    print(name,'eigen V,U',np.linalg.eigvalsh(V),np.linalg.eigvalsh(U))
    for den in [10,100,1000,10000,1000000]:
        W=np.round(V*den)/den;L=4*I-phi(W)
        if min(np.linalg.eigvalsh(W)[0],np.linalg.eigvalsh(L)[0])<=0:continue
        v=np.trace(B@np.linalg.inv(L)+H@np.linalg.inv(W))/2
        print(name,'den',den,'v',v,'f',1.748856251524+4*G*v)
        if v<.898:
            Path('checks/dual_'+name+'.json').write_text(json.dumps(dict(den=den,V_num=np.rint(W*den).astype(int).tolist()),indent=1)+'\n')
            break
A,P,X=input_signed()
solve(P,X,'original');solve(np.eye(len(P))-P,X,'opposite')
