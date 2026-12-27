"""Independent contraction via the four Bell components with and without
spin reversal on the test bit. Realized isometries before any relaxation."""
import numpy as np
from adversary import rand,qr,joint,norm,S,G
from dense_checks import family
from itertools import product
I=np.eye(2)
sig=np.array([I,[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
spin=np.array([[0.,1.],[-1.,0.]])
D4=np.eye(16)[::5]
A4=D4[0];t=D4.sum(0);h=np.ones(16)
F=np.eye(16).reshape(4,4,16).swapaxes(0,1).reshape(16,16)
chars=np.array([[(-1)**((i&j).bit_count()) for j in range(8)] for i in range(8)])
W=[np.diag(np.repeat(r[:4],4)) for r in chars]
v=[W[j]@t for j in range(8)]
eta=np.array([(-1 if i%4 else 1)*(-1 if i>=4 else 1) for i in range(8)])
def realign(q):return q.reshape(4,4,4,4).swapaxes(1,2).reshape(16,16)
def Ymake(A,x):
    k=len(x);p=len(A)//4
    U=A.reshape(2,2,p,2*k)
    us=np.array([np.einsum('ab,abij->ij',(s@spin).conj()/np.sqrt(2),U)@np.kron(s,np.eye(k)) for s in sig])
    Y=np.array([us@np.kron(s,np.eye(k)) for s in sig])
    return np.concatenate([Y,Y.conj()@np.kron(spin.T,np.eye(k))])
def audit(U,x):
    d=2*len(x);r=joint(U,np.diag(x),der=False)
    Z=Ymake(U,x);x0=np.tile(x,2)/np.sqrt(2)
    Y=(Z.conj().transpose(0,1,3,2)[:,:,None]@Z[:,None,:]).reshape(8,16,d,d)
    E=(chars@Y.reshape(8,-1)/8).reshape(8,16,d,d)
    err=0
    for i in range(8):
        q=np.sum(v[i][:,None,None]*E[i],axis=0)
        err=max(err,norm(q-(i==0)*np.eye(d)))
    H=np.array([(y.conj()@y.T).real for y in (E*np.sqrt(x0)[:,None]*np.sqrt(x0)).reshape(8,16,-1)])
    z=np.array([(y.conj()@y.T).real for y in (E*x0).reshape(8,16,-1)])
    v0=t@H[0]@h/4
    r0=sum(2*eta[i]*((v[i]-2*A4)@H[i]@(v[i]-2*A4)) for i in range(8))
    err=max(err,abs(r[2]-v0),abs(r[1]-r0),abs(t@H[0]@t-1))
    L=np.kron(np.eye(4),(t@H[0]).reshape(4,4))-sum(W[i]@z[i]@W[i] for i in range(8))
    err=max(err,-np.linalg.eigvalsh(L)[0])
    for w0 in [0,.8,1.65,3.1]:
        w=x0*np.exp(-1j*w0*np.log(x0))
        Hc=np.array([np.einsum('abij,i,j->ab',(y[:,None].conj()*y[None,:]).real,w,w.conj()) for y in E])
        for i in range(8):
            R=realign((chars[i]@Hc.reshape(8,-1)).reshape(16,16))
            err=max(err,-np.linalg.eigvalsh(R)[0],norm(R-R.conj().T))
    assert err<1.e-9,(err,r,r0,v0)
    return err
if __name__=='__main__':
    rng=np.random.default_rng(282338)
    out=[]
    for k in [1,2,3,4,6]:
        for ic in range(2):
            for j in range(6):
                U=qr(rand(rng,(4*((k+1)//2+j%3),2*k),ic))
                x=rng.uniform(.05,1,k)
                out.append(audit(U,x/norm(x)))
    print('PASS reconstructed f,r,v, physical projection and four phase contractions for',len(out),'max err',max(out))

