"""Check the entire physical phase identity by direct contraction.
No spin or solver routines. Separately construct all four Choi product Grams.
"""
import numpy as np,json
from pathlib import Path
from fractions import Fraction
from adversary import qr,rand,norm,joint,signed_swap_rows
from dense_checks import family
S=5.197042499290087486;g=4/(S-1);omega=np.pi/2/np.log(S/2)
def decode():
    q=json.loads(Path('checks/control_kernel.json').read_text())
    def read(k):
        return np.array([[sum(float(Fraction(y))*S**j for j,y in enumerate(v)) for v in r] for r in q[k]])
    return read('L'),[read('P0'),read('Q0'),read('P1r')+1j*read('P1i'),read('Q1r')+1j*read('Q1i')]
L,ext=decode()
e=np.eye(9);D=e[0];P=e[4];N=e[8];H=e[1]+e[3];J=e[5]+e[7]
t=D+P+N;tm=D-P-N
flip=e.reshape(3,3,9).transpose(1,0,2).reshape(9,9)
W=np.diag([1]*3+[-1]*6)
def sh(M):return M.reshape(3,3,3,3).transpose(0,2,1,3).reshape(9,9)
def fprod(Y,Z):return np.vdot(Y,Z).real
def gram(X):
    q=X.reshape(9,-1)
    return q@q.conj().T
def data(U,x,exact=False):
    k=len(x);p=len(U)//4
    M=U.reshape(2,2,p,2,k)
    xh=x**.5
    R=(U.conj().T@signed_swap_rows(U)).reshape(2,k,2,k)
    r0=sum(norm(xh[:,None]*R[i,:,i,:]*xh)**2 for i in (0,1))
    _,r,v=joint(U,np.diag(x),der=False)
    Z=[];extra=0;err=0
    for i in [0,1]:
        j=1-i
        TT=np.vstack([M[i,i,:,i],M[j,j,:,i]])
        extra+=g*norm(M[j,j,:,i]*x)**2
        P0=np.vstack([M[j,i,:,j],np.zeros((p,k))])
        N0=np.vstack([M[i,j,:,j],np.zeros((p,k))])
        Z.append(np.stack([TT,P0,N0]))
    ys=[(a.conj().transpose(0,2,1)[:,None]@a[None,:]).reshape(9,k,k) for a in Z]
    Y=[(ys[0]+ys[1])/np.sqrt(2),(ys[0]-ys[1])/np.sqrt(2)]
    real=[(y[:,None].conj()*y[None,:]).real for y in Y]
    mats=[np.einsum('abij,i,j->ab',y,x,x) for y in real]
    U0,V=mats
    target=(D+J)@U0@(D+J)+(D-J)@V@(D-J)+g*t@U0@(D+P+H)
    err=max(err,abs(target-(r0+4*g*v+extra)),abs(t@U0@t-2),norm(tm@V))
    eA=err
    B=[np.einsum('abij,j->ab',y,x*x) for y in real]
    leak=np.kron(np.eye(3),(t@U0).reshape(3,3))-B[0]-W@B[1]@W
    pred=np.zeros((9,9))
    for i in [0,1]:
        j=1-i
        q=np.concatenate([Z[i][0],Z[j][1],Z[j][2]],axis=0)
        for col in range(k):
            A=np.zeros((6*p,9),dtype=U.dtype)
            for a,h0 in enumerate([i,j,j]):A[2*p*a:2*p*(a+1),3*a:3*(a+1)]=Z[h0][:,:,col].T
            pred+=x[col]**2*(A.conj().T@(A-q@(q.conj().T@A))).real
    err=max(err,norm(pred-leak));sl=[fprod(L,leak)]
    eB=err;ed=[]
    for no,w in enumerate([0,omega]):
        z=x*np.exp(-1j*w*np.log(x))
        K=[np.einsum('abij,i,j->ab',y,z,z.conj()) for y in real]
        for a,s in enumerate([1,-1]):
            F=sh(K[0]+s*K[1]);A=0
            for i in (0,1):
                for y in (Z,[q.conj() for q in Z]):
                    X=np.einsum('abi,i,cdi->acbd',y[i],z,y[i^a].conj())
                    A=A+gram(X)/2
            err=max(err,norm(F-A));ed.append(norm(F-A))
            sl.append(fprod(ext[2*no+a],A))
    ell=L.reshape(3,3,3,3).trace(axis1=0,axis2=2).ravel()
    r1=0
    for h0,sg in enumerate([1,-1]):
        A=L if h0==0 else W@L@W
        M0=-np.outer(D+sg*J,D+sg*J)-sh(ext[0]+sg*ext[1])
        if h0==0:
            f=g*(D+P+H)+ell
            M0+=S*np.outer(t,t)/2-(np.outer(t,f)+np.outer(f,t))/2
        M1=-sh(ext[2]+sg*ext[3])
        for i in range(k):
            for j in range(k):
                z=x[j]/x[i];ang=w*np.log(z)
                Z0=M0+(z*A+flip@A@flip/z)/2+np.cos(ang)*M1.real+np.sin(ang)*M1.imag
                m=fprod(Z0,real[h0][:,:,i,j])
                assert m>=-2e-11,(i,j,m)
                r1+=m*x[i]*x[j]
    sl.append(r1)
    err=max(err,abs(S-target-sum(sl)))
    assert min(sl)>-1e-10 and err<2e-10,(k,err,eA,eB,ed,sl,S-target-sum(sl),r0,v,extra,target)
    if exact:assert abs(S-target)<1e-10
    return err,S-target,max(sl),r-r0
if __name__=='__main__':
    rng=np.random.default_rng(2026122702)
    rows=[];equality=[]
    for k in range(1,9):
        for j in range(16):
            p=(k+1)//2+1+j%2
            U=qr(rand(rng,(4*p,2*k),j%2))
            x=np.exp(rng.uniform(-17,0,k)) if j%4<2 else np.ones(k)
            x=x/norm(x)
            rows.append(data(U,x))
    for p in (2,4,8,12):
        for ic in (0,1):
            # Build aligned axes using the cubic seed, followed by a common private rotation.
            h=p//2;m=2*p;k=3*h
            U=np.zeros((4,p,2,k));x=np.zeros(k)
            for a in range(h):
                t0=rng.uniform(.1,1)
                x[3*a:3*a+3]=[t0,t0,t0*2/S]
                for i in (0,1):
                    for z in [0,1]:U[2*z+i,2*a+i,z,3*a+i]=1
                    U[2*i+1-i,2*a+i,1-i,3*a+2]=1
            V=qr(rand(rng,(p,p),ic))
            U=np.kron(np.eye(4),V)@U.reshape(4*p,2*k)
            assert norm(U.conj().T@U-np.eye(2*k))<1e-10
            equality.append(data(U,x/norm(x),True))
    print('PASS physical phase contraction',len(rows),'random gates,',len(equality),'cubic direct sums')
    print('max error',max(r[0] for r in rows+equality),'max equality slack',max(abs(r[1]) for r in equality))
    print('random samples where r exceeds diagonal surrogate',sum(r[3]>1e-8 for r in rows))

