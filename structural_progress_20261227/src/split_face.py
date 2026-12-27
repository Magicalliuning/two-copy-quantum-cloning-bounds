"""Diagnose a smaller face of the exact affine system."""
from split_fit import *
def mat(file):
    x=np.load(file)
    B=read()
    L=B[2].reshape(len(x['x']),-1)
    return (x['x']@L).reshape(32,32)
def face(L,coarse=False):
    v,h=la.eigh(L)
    print('spectrum',v[:21].round(10),flush=True)
    Q=h[:,:18]@h[:,:18].T
    ids=[r for r in range(32) if (r//8).bit_count()-(r%8).bit_count()==-1]
    print('coordinates',ids,flush=True)
    T=Q[np.ix_(ids,ids)]
    J=la.orth(T,rcond=1.e-5)
    _,_,g=la.qr(J.T,pivoting=True,mode='economic')
    Z=J@np.linalg.inv(J[g[:len(J.T)]])
    print('rank',len(J.T),'rref',Z.round(6),flush=True)
    if coarse:print('matrix',T.round(6),flush=True)
    return Q
def main():
    q0=None
    for f in sys.argv[1:]:
        q=face(mat(f),q0 is None)
        if q0 is None:q0=q
        else:print('projector distance',np.linalg.norm(q-q0),flush=True)
if __name__=='__main__':main()

