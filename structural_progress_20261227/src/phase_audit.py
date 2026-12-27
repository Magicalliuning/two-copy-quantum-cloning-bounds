"""Independent test of the physical side of the full spectral phase bound.
Reconstruct product Grams directly from gate columns and audit the contraction
against the exact checker's coefficients, without using the SDP solver.
"""
from adversary import qr,rand,norm,joint,cubic
from exact_phase import system,sc,unit,g,Q
from pathlib import Path
import numpy as np,json,sys
def sh(A):return A.reshape(8,8,8,8).swapaxes(1,2).reshape(64,64)
def ip(A,B):return np.vdot(A,B).real
def audit(file,err,nrep=8,system=system,extra=None):
    rgen=np.random.default_rng(25923704)
    data=json.loads(Path(file).read_text())
    assert ('more' in data)==(extra is not None)
    pol=[]
    for sign in [1,-1]:
        mats,fq=system(data,sign,Q(err))
        pol.append(np.array(mats,float)/float(sc))
    T=data['T']/unit
    a,c,e=np.array(data['coef'])/1e6;L=np.array(data['L'])/unit
    def test(A,x):
        k=len(x);p=len(A)//4
        C=A.reshape(4,p,2,k).transpose(2,0,1,3)[::-1].copy()
        C[1]*=-1;C=C.reshape(8,p,k)
        E=np.einsum('apj,bpl->abjl',C.conj(),C).reshape(64,k,k)
        # Reconstruct physical projection by projecting each set of output columns.
        res=np.zeros((32,32))
        for i in range(k):
            z=np.kron(np.eye(4),C[:,:,i].T)
            y=z-A@(A.conj().T@z)
            res+=x[i]**2*(y.conj().T@y).real
        s=[ip(res,L)];margin=0.
        y=[E.real,E.imag];de=0.
        for term in data['terms']:
            w=term['freq']/1e6;z=x*np.exp(-1j*w*np.log(x))
            mats=[np.einsum('ajl,bjl,j,l->ab',t,t,z,z.conj(),optimize=True) for t in y]
            for typ,sg in [('P',1),('Q',-1)]:
                M=(np.array(term[typ+'r'])+1j*np.array(term[typ+'i']))/unit
                G=0.
                for V in (C,C.conj()):
                    X=np.einsum('apj,cqj,j->acpq',V,V.conj() if sg>0 else V,z,optimize=True).reshape(64,-1)
                    G+=X@X.conj().T/2
                de=max(de,norm(G-sh(mats[0]+sg*mats[1])))
                s.append(ip(G,M))
        W=x[None,:]/x[:,None]
        co=[np.ones_like(W),W,1/W]
        for t in fq:co += [np.cos(float(t)*np.log(W)),np.sin(float(t)*np.log(W))]
        for B,U in zip(pol,y):
            K=np.einsum('rjl,rab->jlab',np.array(co),B)
            terms=np.einsum('ajl,jlab,bjl,j,l->jl',U,K,U,x,x)
            s.append(terms.sum())
            assert terms.min()>-2e-12,terms.min()
            margin+=np.einsum('ajl,ajl,j,l->',U,U,x,x)
        f,r,v=joint(A,np.diag(x),g=float(g),der=False)
        J=(A[:2*p,:k]+A[2*p:,k:])/2
        m0=2*(v-norm((J*x)@J.T)**2)
        z0=T+float(Q(err))*margin-(a*f+c*v+e*m0)
        if extra is not None:z0-=extra(A,x,J,data)
        assert margin<=8+1.e-11 and min(s)>-2.e-11
        assert abs(z0-sum(s))<1e-10 and de<1e-10,(k,p,z0,s,de)
        return abs(z0-sum(s)),de,margin,min(s)
    rows=[]
    for k in range(1,9):
        for j in range(nrep):
            p=(k+1)//2+j%3
            U=qr(rand(rgen,(4*p,2*k),j%2))
            x=np.exp(rgen.uniform(-20,0,k)) if j%4<2 else np.ones(k)
            rows.append(test(U,x/norm(x)))
    for j in range(1,5):
        A,X=cubic(4*j,j);h=np.flatnonzero(X.diagonal())
        B=A[:,np.r_[h,h+len(X)]];x=X.diagonal()[h]
        rows.append(test(B,x))
        y=qr(rand(rgen,(2,2),1))
        U=np.kron(np.kron(y,y),np.eye(2*j))@B@np.kron(y.conj().T,np.eye(len(x)))
        rows.append(test(U,x))
    z=np.array(rows)
    print('PASS phase audit',file,'gates',len(z),'residual',z[:,0].max(),'Gram difference',z[:,1].max(),
          'max trace H',z[:,2].max(),'smallest auxiliary term',z[:,3].min(),flush=True)
if __name__=='__main__':audit(*sys.argv[1:])

