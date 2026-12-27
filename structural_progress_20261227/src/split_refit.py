"""Facial reduction within the physical two-copy model."""
from split_fit import *
from split_face import mat
def extL(t):
    V=mat(t)
    v,q=la.eigh(V)
    Z=q[:,:18]@q[:,:18].T
    W0=integer(Z*18,rtol=.02)
    assert np.all(W0@W0==18*W0)
    B=independent(W0)
    assert len(B)==18
    return B.T
def initial():
    Z=dict(np.load('tmp/split_contacts.npz'))
    U=extL('tmp/split_fit_1_10.npz')
    assert np.linalg.norm((np.eye(32)-U@la.pinv(U))@Z['L'][0])<1.e-8
    Z['L']=np.stack([U,U*0])
    return extend(Z)
def main(args):
    stage=args[0];path=Path('tmp/split_face_'+stage+'.npz')
    if not path.exists():
        if stage=='l':Z=initial()
        else:raise ValueError(stage)
        np.savez(path,**Z)
    Z=dict(np.load(path))
    V=read();M=base_affine(V);A=constraints_eq(M,Z)
    for t in args[1:]:
        solve(V,M,Z,A,float(Fraction(t)),stage+'_'+t.replace('/','_'))
if __name__=='__main__':main(sys.argv[1:])

