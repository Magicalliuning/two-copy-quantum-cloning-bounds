import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
np.set_printoptions(precision=9,suppress=True,linewidth=160)
s=5.197042499290087; g=4/(s-1)
I=np.eye(64)
def F(a,b): return I.reshape([2]*6+[64]).swapaxes(a,b).reshape(64,64)
def D(a,b):return 2*F(a,b)-I
H=4*F(0,3)@F(1,2)@F(4,5)+g*(2*I-F(0,1)-F(3,4))
C=[]
for i in [3,4,5]:
    j,k=[j for j in [3,4,5] if j!=i]
    C.extend([D(0,i)+D(3,i-3),D(0,i)@D(j,k)+D(3,i-3)@D(j-3,k-3)])
C=np.array(C)
def state():
    A=np.eye(8)[:,[0,5,1,3,4,2,6,7]]
    U=A.reshape(2,2,2,2,4).transpose(3,0,1,2,4)[::-1].copy()
    U[1]*=-1
    M=np.einsum('ijkaq,lonbq,q->ijklonab',U,U,np.array([1.,2/s,0,1])).reshape(64,-1)
    return M/np.linalg.norm(M)
def calc(C=C,H=H,M=None):
    if M is None:M=state()
    B=np.stack([(c@M).ravel() for c in C],axis=1)
    t=np.linalg.lstsq(B,((s*I-H)@M).ravel(),rcond=1e-10)
    print('test',np.vdot(M,H@M),np.array([np.vdot(M,c@M) for c in C]),'linear',t)
    print('LS eig',np.linalg.eigvalsh(H+np.einsum('a,aij->ij',t[0],C))[-15:])
    x=np.zeros(len(C))
    for b in (3.,25.,200.,1600.,16000.,1e6,1e8):
        def obj(x):
            A=H+np.einsum('a,aij->ij',x,C)
            w,v=np.linalg.eigh(A)
            p=np.exp(b*(w-w[-1]))
            return w[-1]+np.log(p.sum())/b,np.einsum('ij,aij->a',(v*(p/p.sum()))@v.T,C)
        res=minimize(obj,x,jac=True,method='BFGS',options={'gtol':1e-10,'maxiter':300})
        x=res.x
        print('beta',b,'f',res.fun,'t',x,'eig',np.unique(np.round(np.linalg.eigvalsh(H+np.einsum('a,aij->ij',x,C))[-25:],8)))
if __name__=='__main__':calc()
