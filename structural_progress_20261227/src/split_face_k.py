"""Inspect the final two Gram slacks and attempt small integer nullspaces."""
from split_fit import *
def rational(R,tol=2e-4):
    rank=R.shape[1]
    _,_,q=la.qr(R.T,pivoting=True,mode='economic')
    Z=R@np.linalg.inv(R[q[:rank]])
    Z[np.abs(Z)<tol]=0
    dens=np.arange(1,361);F=dens[:,None]*Z.ravel()
    err=abs(np.rint(F)-F).max(axis=1)
    d=int(1+np.argmin(err))
    print('rational rank',rank,'rref errors',d,err[d-1],'examples',np.unique(np.round(Z,4))[:28],flush=True)
    if err[d-1]<.1:
        return np.rint(d*Z).astype(np.int64)
def face(tag,suffix='k',save=False):
    V=read();m=base_affine(V)
    file='tmp/split_fit_'+tag+'.npz';d=np.load(file)
    Z=dict(np.load('tmp/split_face_'+tag.split('_')[0]+'.npz'))
    for k,ord0 in [('Kp',1),('Km',-1)]:
        H=m[k];U=restrict(k)
        C=(np.r_[d['x'],fixed(d['eta'])]@H.reshape(len(H),-1)).reshape(64,64)/16
        w,v=la.eigh(U.T@C@U)
        print('face',k,'eigs',w.round(8),flush=True)
        B=U@v[:,w<5e-7]
        z=rational(B)
        if z is not None and save:
            Z[k]=np.stack([z,z*0])
        T=U@v[:,w>=5e-7]
        rational(T)
        for a in [1,-1]:
            J=la.orth(B+a*F@B,rcond=1e-5)
            rational(J)
    if save:np.savez('tmp/split_face_'+suffix+'.npz',**Z)
if __name__=='__main__':face(sys.argv[1],sys.argv[2],True)

