"""Identify nullspaces in the transfer-matched cubic equality model."""
from control_phase import *
def unpack(x,omega):
    ys=[];i=1
    def get(d,skew=False):
        nonlocal i
        q=np.zeros((d,d));a,b=np.tril_indices(d,-1 if skew else 0)
        q[a,b]=x[i:i+len(a)];q[b,a]=q[a,b]*(-1 if skew else 1)
        i+=len(a)
        return q
    l=get(9)
    for s in ([0]+list(omega)):
        for h in ['p','q']:
            tot=0
            for u in [B,Z]:
                yy=get(len(u))
                if s:yy=yy+1j*get(len(u),True)
                tot+=pin(u,yy)
            ys.append(tot)
    assert i==len(x)
    return [l]+ys
def coeff(z,sg):
    l,p0,q0,p1,q1=z
    tD=D+sg*J
    E=-np.outer(tD,tD)-resh(p0+sg*q0)
    if sg==1:
        ell=l.reshape(3,3,3,3).trace(axis1=0,axis2=2).ravel()
        ff=G*(D+P+T)+ell
        E+=S/2*np.outer(t,t)-(np.outer(t,ff)+np.outer(ff,t))/2
    L1=l if sg==1 else sgn@l@sgn
    M1=-resh(p1+sg*q1)
    return E,L1,flip@L1@flip,M1.real,M1.imag
def report(x):
    h=D+P+T;n=N;d=q[6]+q[7]
    k=2/S;g=np.log(S/2);w=np.pi/(2*g)
    z=unpack(x,[w])
    l,p0,q0,p1,q1=z;rt=la.orth(np.vstack([h,n]).T)
    print('stationarity',d@l@d-k*k*d@flip@l@flip@d,flush=True)
    for w0,Y,r in zip(['L','P0','Q0','P1','Q1'],z,[np.zeros_like(h),h+k*n,n,h+1j*k*n,n]):
        print(w0,'spectrum',np.linalg.eigvalsh(Y),'nullres',np.linalg.norm(Y@r),flush=True)
    np.set_printoptions(suppress=True,precision=7,linewidth=168)
    for sg in (1,-1):
        K0,L1,L2,Y,Z0=coeff(z,sg)
        def at(t):return K0+np.exp(t)/2*L1+np.exp(-t)/2*L2+np.cos(w*t)*Y+np.sin(w*t)*Z0
        a=la.orth((B if sg>0 else C).T);b0=la.null_space((t if sg>0 else tm)[None,:])
        dmat=a.T@at(0)@a
        print('diag',sg,np.linalg.eigvalsh(dmat),'h,n',np.linalg.norm(a.T@at(0)@h),np.linalg.norm(a.T@at(0)@n))
        for t0 in [0,.05,.4,.85,g,1.05,1.25,1.6,2.,2.5,4.,6.]:
            print('off',round(t0,5),np.linalg.eigvalsh(b0.T@at(t0)@b0)[:3])
        print('d',np.linalg.norm(b0.T@at(g)@d),'deriv',d@((L1/k-L2*k)/2-w*Y)@d,'L eig',np.linalg.eigvalsh(b0.T@L1@b0))
if __name__=='__main__':
    x=np.load('checks/ctrlphase_half.npz')['x']
    report(x)

