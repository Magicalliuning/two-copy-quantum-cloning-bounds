from phase_audit import audit
from exact_commutator import system
import numpy as np,sys
if not __debug__:raise RuntimeError('run without -O')
def extra(A,x,J,z):
    k=len(x);p=len(A)//4
    C=A.reshape(4,p,2,k).transpose(2,0,1,3).reshape(8,p,k)
    W0,W1=np.hsplit((A[p:2*p]-A[2*p:3*p])/np.sqrt(2),2)
    Q=W0.conj().T@W0+W1.conj().T@W1
    R=A.conj().T@A.reshape(2,2,p,2*k).swapaxes(0,1).reshape(4*p,2*k)
    B=R.reshape(2,k,2,k).swapaxes(1,2)
    if z['kind']=='R':V=B
    elif z['kind']=='spin':
        V=B.copy();H=(B[0,0]+B[1,1])/2
        V[0,0]-=H;V[1,1]-=H
    elif z['kind']=='C':V=np.einsum('aij,bik->abjk',C.conj(),C)
    elif z['kind']=='G':V=Q
    else:raise ValueError
    return -z['more'][0]/10**6*np.linalg.norm((x[None,:]-x[:,None])*V)**2
if __name__=='__main__':audit(*sys.argv[1:],system=system,extra=extra)

