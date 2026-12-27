"""Physical check of t, y, h, j from the untransformed gate."""
from phase_audit import audit
from exact_moment import system
import numpy as np,sys
if not __debug__:raise RuntimeError('run without -O')
def extra(A,x,J,z):
    k=len(x);p=len(A)//4
    B=(A[p:2*p]-A[2*p:3*p])/np.sqrt(2)
    W0,W1=np.hsplit(B,2)
    Q=W0.conj().T@W0+W1.conj().T@W1
    X=Q*x;Y=(J.conj().T@J)*x
    vals=[np.sum(Q.diagonal()*x*x),np.trace(X@X),np.trace(Y@X),np.trace(Y@Y)]
    assert max(abs(np.imag(vals)))<2e-12
    return np.dot(np.array(z['more'])/1e6,np.real(vals))
if __name__=='__main__':audit(*sys.argv[1:],system=system,extra=extra)

