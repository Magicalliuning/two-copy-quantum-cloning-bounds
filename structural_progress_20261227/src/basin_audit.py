"""Diagnostic physical invariants of nonzero-loss stationary points."""
import numpy as np,sys
from pathlib import Path
from adversary import joint,norm,S,signed_swap_rows
from full_space import solve_sym
def tak(X,th=1.e-6):
    n=len(X);H=np.block([[X.real,X.imag],[X.imag,-X.real]])
    t,V=np.linalg.eigh(H)
    y=t[::-1];V=V[:,::-1];nz=y>th
    y=y[nz];U=(V[:n]+1j*V[n:])[:,nz]
    assert norm(X-(U*y)@U.T)<th*np.sqrt(n)*1.01
    return U,y
def audit(path,more=False):
    z=np.load(path);A,X=z['A'],z['X'];n=len(X)
    U,x=tak(X);k=len(x)
    R=A.conj().T@signed_swap_rows(A)
    R=R.reshape(2,n,2,n).transpose(0,2,1,3)
    T=U.conj().T@R@U;K=(A[:n,:n]+A[n:,n:])/2@U
    E=K.conj().T@K
    v=norm(K*x)**2;m0=2*(v-norm((K*x)@K.T)**2)
    f,r,v,G=joint(A,X)
    Pa=np.array([T[0,0]-T[1,1],T[0,1]+T[1,0],1j*(T[0,1]-T[1,0]),T[0,0]+T[1,1]])/2
    Y=(Pa*np.sqrt(x))*np.sqrt(x)[None,:,None]
    M=Y[:3].reshape(3,-1)
    g=np.linalg.eigvalsh((M@M.conj().T).real)
    viol=g[0]+g[1]-2*norm(Y.imag)**2
    b=f'{Path(path).name[7:10]} {str(z.get("phase","-")):5} f {f:.12f} m0 {m0:.8f} ratio {(S-f)/m0:.8f} grad {norm(G):.1e} axis_gap {viol:+.7f}'
    print(b,'k',k,'x',x.round(6),flush=True)
    if more:
        print('E eig',np.linalg.eigvalsh(E).round(6),'comm',norm(E*x-x[:,None]*E))
        print('E',np.round(E,4))
        print('Pauli norms',(norm(Pa,axis=0)).round(4),'G eig',g,'imag',norm(Y.imag))
        print('R singular',np.linalg.svdvals(T.swapaxes(1,2).reshape(2*k,-1)).round(5))
        if k<=6:print(Pa.round(4))
if __name__=='__main__':
    for p in sys.argv[1:]:audit(p,len(sys.argv)<=4)

