"""Find rational PSD multipliers for the two physical Gram inequalities.
The certificate checker itself neither uses the solver nor assumes spin invariance.
"""
from spin_relax import *
import json
from pathlib import Path
unit=10**12
def roundmat(A,pad=2e-10):
    return np.rint(((A+A.T)/2+pad*np.eye(len(A)))*unit).astype(np.int64)
def general():
    data=np.load("checks/spin_relax.npz")
    z=data["dual"][1:];start=0
    def unpack(n):
        nonlocal start
        t=np.zeros((n,n));i,j=np.tril_indices(n)
        t[i,j]=t[j,i]=z[start:start+len(i)]/np.where(i==j,1.,np.sqrt(2));start+=len(i)
        return t
    for d,_,_ in raw:unpack(d)
    PH=np.zeros((64,64));PQ=np.zeros((64,64))
    for j in range(4):
        for sgn in [-1,1]:
            A=restrict(j,sgn);d=A.shape[1]
            if not d:continue
            L=chain(A,j)
            for Q0 in (PH,PQ):
                M0=unpack(d)
                Q0+=sum(t@M0@t.T for t in L)/len(L)
    PH=W.T@PH@W
    assert start==len(z)
    P0=roundmat(PH);Q0=roundmat(PQ)
    a=P0/unit;u=Q0/unit
    f=G*(np.outer(p,b)+np.outer(b,p))/2
    r=sum(np.outer(V[i,j],V[j,i]) for i in range(2) for j in range(2))
    print('P, Q min eigenvalues',np.linalg.eigvalsh(a)[0],np.linalg.eigvalsh(u)[0])
    for sign in [1,-1]:
        k0=kill if sign==1 else np.vstack([kill,p])
        M0=5.2375395*np.outer(p,p)-f-shape(a)-sign*(r+shape(u))
        M0=(M0+F@M0@F)/2
        U=la.null_space(k0)
        print('full dual slack',sign,np.linalg.eigvalsh(U.T@M0@U)[:15])
    Path('checks/physical_dual.json').write_text(json.dumps(dict(unit=unit,PH=P0.tolist(),PQ=Q0.tolist()))+'\n')
def control():
    import controls_psd as t
    data=np.load('checks/control_state.npz')
    Z=[roundmat(data['q%d'%i]) for i in range(4,8)]
    def lin(x):
        m,q,r=t.build(x)
        return 2.59940529*q-r-sum(np.vdot(a,b/unit) for a,b in zip(m[4:],Z))
    mm=[np.zeros((j,j)) for j in t.sizes]
    for e1,(h,i,j) in zip(np.eye(t.nvar),t.labels):
        mm[h][i,j]=mm[h][j,i]=lin(e1)/(1+int(i!=j))
    print('control min multipliers',*[np.linalg.eigvalsh(m/unit)[0] for m in Z])
    for i,m in enumerate(mm):print('control slack',i,np.linalg.eigvalsh(m))
    Path('checks/control_dual.json').write_text(json.dumps(dict(unit=unit,Q=[t.tolist() for t in Z]))+'\n')
if __name__=='__main__':general();control()
