import numpy as np
from full_space import symbasis,S,G
from reduced import input_signed,kron,ptr,phi
A,P,X=input_signed()
def Ldual(P,U,V):
    n=len(P);m=n//2
    R=np.eye(n)-2*P
    mat=lambda r:r.reshape(2,m,2,m).transpose(0,2,1,3)
    v=np.zeros((m*m,m*m));r=np.zeros_like(v)
    Q=mat(np.linalg.inv(U));W=mat(np.linalg.inv(V));T=mat(R)
    F=mat(P);H=mat(np.eye(n)-P)
    for i in (0,1):
        for j in (0,1):
            r+=np.kron(T[i,j],T[j,i])
            v+=np.kron(F[i,j],Q[i,j])+np.kron(H[i,j],W[i,j])
    L=r+2*G*v
    B=symbasis(m)
    return np.linalg.eigvalsh(B.T@L@B)[-1],np.linalg.eigvalsh((L+L.reshape(m,m,m,m).transpose(1,0,3,2).reshape(m*m,m*m))/2)[-1]
if __name__=='__main__':
    for P in [P,np.eye(8)-P]:
        for d in [.01,.05,.1,.2,.25,.33,.4,.5,.6,.7,.8]:
            V=np.eye(8)-(1-d)*P
            U=4*np.eye(8)-phi(V)
            print('V=I-(1-d)P','d=',d,Ldual(P,U,V))
