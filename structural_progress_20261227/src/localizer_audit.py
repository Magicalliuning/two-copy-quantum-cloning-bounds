"""Physical comparison using the original gate and C_a x columns."""
from phase_audit import audit
import numpy as np,sys
from exact_localizer import system
if not __debug__:raise RuntimeError('run without -O')
def extra(A,x,J,z):
    k=len(x);p=len(A)//4
    W0,W1=np.hsplit((A[p:2*p]-A[2*p:3*p])/np.sqrt(2),2)
    G=W0.conj().T@W0+W1.conj().T@W1
    h,r,s=np.array(z['ineq'])/1e6
    Y=h*np.eye(k)+r*G+s*(J.conj().T@J)
    C=A.reshape(4,p,2,k).transpose(2,0,1,3)[::-1].copy()
    C[1]*=-1;C=C.reshape(8,p,k)
    X0=np.stack([C[2]-C[4],C[3]-C[5]])
    X1=np.stack([C[1]-C[2],C[5]-C[6]])
    T=np.stack([np.sqrt(3)*C[0],C[1]+C[2]+C[4],C[3]+C[5]+C[6],np.sqrt(3)*C[7]])
    def gram(A,B):return np.einsum('tpi,tpj->ij',A.conj(),B)
    basis=[gram(X0,X0),gram(X1,X0)+gram(X0,X1),gram(X1,X1),gram(T,T)]
    out=0
    for offset,U in [(0,Y),(4,Y.conj())]:
        D=sum(a*B/z['unit'] for a,B in zip(z['loc'][offset:offset+4],basis))
        out+=np.trace((D*x)@(U*x)).real
    return out
if __name__=='__main__':audit(*sys.argv[1:],system=system,extra=extra)

