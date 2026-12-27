"""Physical identity check, numerically independent of the basis and fitting.
Only the exact_split.py proof supports the exact PSD claims."""
import numpy as np,sys,json
from pathlib import Path
from adversary import qr,rand,norm,cubic,joint,S,G
if not __debug__:raise RuntimeError('run without -O')
TR=np.eye(64).reshape(8,8,64).swapaxes(0,1).reshape(64,64)
eta0=np.array([0.,1.,-1.,0.])
PH=np.kron(np.outer(eta0,eta0)/2,np.eye(16))
def physical(p,k,h,ic,rng):
    W=qr(rand(rng,(2*p,k),ic));V=qr(rand(rng,(k,k),ic))
    U=np.zeros((4*p,2*k),dtype=complex)
    for j in range(k):
        if j<h:M=np.eye(2)
        else:
            a,b,c=rng.normal(size=3)
            if not ic:b=0
            M=np.array([[c,a-1j*b],[a+1j*b,-c]])/np.sqrt(a*a+b*b+c*c)
        for r in (0,1):U[:,r*k+j]=np.kron(M[:,r],W[:,j])
    return U@np.kron(np.eye(2),V)
def arrays(f):
    z=json.loads(Path(f).read_text());q=z['den']
    eta=z['eta'][0]/z['eta'][1]
    def read(k):
        v=np.array(z[k],dtype=np.float64)/q
        return v[0]+S*(v[1]+S*v[2])
    return eta,*map(read,['P','Q','L','U','X'])
def ip(a,b):return np.vdot(a,b).real
def align(A):return A.reshape(8,8,8,8).swapaxes(1,2).reshape(64,64)
def audit(data,U,x):
    eta,P,Q,L,V,X=data
    p,k=len(U)//4,len(x)
    assert norm(U.conj().T@U-np.eye(2*k))<1.e-11
    W=(U[:2*p,:k]+U[2*p:,k:])/2;D=W.conj().T@W
    C=U.reshape(4,p,2,k).transpose(2,0,1,3)[::-1].copy()
    C[1]*=-1;C=C.reshape(8,p,k)
    T=np.einsum('aij,bil->abjl',C.conj(),C).reshape(64,k,k)
    YY=np.sqrt(x[:,None]*x[None,:])
    A=[];B=[]
    for E in [T.real,T.imag]:
        Z=(E*YY).reshape(64,-1);Y=(E*x).reshape(64,-1)
        A.append(Z@Z.T);B.append(Y@Y.T)
    H=A[0]+A[1];Q0=A[0]-A[1]
    B0=B[0]+B[1];D0=np.kron(np.eye(2),L)+X
    rho=np.einsum('aij,bij,j->ab',C.conj(),C,x*x).real
    res=np.kron(np.eye(4),rho)-B0.reshape(2,32,2,32).trace(axis1=0,axis2=2)
    f,r,v=joint(U,np.diag(x),der=False)
    m0=2*(v-norm((W*x)@W.T)**2)
    rest=[ip(P,align(H)),ip(Q,align(Q0)),ip(L,res)]
    local=[]
    for i in [0,1]:
        for t in (1,-1):local.append(.5*ip(D0+t*V[i],B[i]-t*A[i]@TR))
    c=S-f-eta*m0-ip(L,np.kron(np.eye(4),rho))-rest[0]-rest[1]+sum(ip(G0,a@TR) for G0,a in zip(V,A))
    eq=(S-f-eta*m0)-sum(rest+local+[c])
    # Evaluate the last Gram slacks on actual unweighted coordinate vectors.
    e=[];off=0.
    for ix,T0 in enumerate([T.real,T.imag]):
        for j,l in np.ndindex(k,k):
            y=T0[:,j,l]*YY[j,l]
            z=y.reshape(2,4,2,4);z0=z.transpose(0,2,1,3)
            J=(z0[0,0].trace()+z0[1,1].trace())/2
            K=0.
            for a,b,t in np.ndindex(2,2,2):
                K+=(-1)**(a+b)*z0[a,b,2*(1-a)+t,2*(1-b)+t]
            R0=z0[:,:,[0,1,2,3],[0,2,1,3]].sum(axis=-1)
            val=S*J**2-(G+eta/2)*J*K-(-1)**ix*(np.trace(R0@R0)-eta*K*K/8)
            val-=ip(P+(-1)**ix*Q,align(np.outer(y,y)))
            val-=J*ip(L,np.kron(np.eye(4),y.reshape(8,8)))
            yf=TR@y
            val+=.5*(ip(V[ix],np.outer(y,yf))+ip(V[ix],np.outer(yf,y)))
            e.append(val)
    # Original slacks may be averaged under F. Use a pair-average for positivity.
    z=np.array(e).reshape(2,k,k);z=(z+z.transpose(0,2,1))/2
    errors=[abs(eq),abs(sum(e)-c),norm(B0@PH-PH@B0),abs(ip(X,B0)),norm(D@D-D)]
    assert max(errors)<2e-10 and min(rest+local+[z.min()])>-2.e-10,(errors,rest,local,z.min())
    return errors+[m0,norm(D*x-x[:,None]*D.conj()),S-f-eta*m0]
def main(f):
    d=arrays(f)
    rng=np.random.default_rng(202612277)
    rows=[]
    for ic in range(2):
        for p in [2,3,4,5]:
            for j in range(12):
                k=2*p-(j%3);h=j%(k+1)
                U=physical(p,k,h,ic,rng)
                x=np.exp(rng.uniform(-9,0,k)) if j%2 else np.ones(k)
                rows.append(audit(d,U,x/norm(x)))
    for j in range(1,4):
        U,X=cubic(4*j,j);h=np.flatnonzero(X.diagonal())
        U=U[:,np.r_[h,h+4*j]]
        for ic in (0,1):
            for l in range(4):
                v=np.eye(len(h)) if l==0 else qr(rand(rng,(len(h),len(h)),ic))
                rows.append(audit(d,U@np.kron(np.eye(2),v),X.diagonal()[h]))
    a=np.array(rows)
    print('PASS physical split',f,'samples',len(a),'positive m0',sum(a[:,5]>1.e-7),'max m0',a[:,5].max(),'residuals',a[:,:5].max(axis=0),'minimum gap',a[:,-1].min(),flush=True)
if __name__=='__main__':main(sys.argv[1])

