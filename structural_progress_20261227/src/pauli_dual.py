"""Phase relaxation of the eight sign-character matrices. Numerical only."""
from pauli_cube import *
from phase_dual import packfield,basis_mats
import scipy.linalg as la,scipy.sparse as sp,clarabel as cb
import sys,itertools
def act(p):
    a=np.eye(4)[:,[0]+list(p)]
    return np.kron(a,a)
ii=np.eye(16);r12=act([2,1,3]);r23=act([1,3,2]);rot=act([2,3,1])
def reps(sub=None,flip=0,kill=None):
    k=[]
    if flip:k.append(F-flip*ii)
    if kill is not None:k.append(kill[None,:])
    def sp0(*G):return la.null_space(np.vstack(k+list(G)),rcond=1e-9)
    if sub is None:
        S0=sp0(r12-ii,r23-ii)
        S1=sp0(r12+ii,r23+ii)
        U0=sp0(r23-ii,ii+rot+rot.T)
        L=[S0],[S1],[U0,(rot-rot.T)@U0/np.sqrt(3)]
    else:L=[[sp0(sub-ii)],[sp0(sub+ii)]]
    return [item for item in L if item[0].shape[1]]
def buildcube(freq):
    items=[];n=1
    def put(typ,mul,s=0):
        nonlocal n
        a,b=basis_mats(mul)
        rr=slice(n,n+len(a));n+=len(a)
        if s:
            u,y=basis_mats(mul,True)
            qq=slice(n,n+len(u));n+=len(u)
        else:u=y=qq=None
        items.append((typ,s,(a,b,rr),(u,y,qq)))
    for z in reps():put(-1,z)
    for w in [0]+freq:
        for g0 in [0,1,4,5]:
            rp=None if g0%4==0 else r23
            for parity in [1,-1]:
                for z in reps(rp,parity):put(g0,z,w)
    def empty(d=16):return np.zeros((n+1,d,d))
    rows=[];dims=[]
    def add(Z):
        s=packfield(Z)
        s[abs(s)<1.e-11]=0.
        rows.append(sp.csc_matrix(s));dims.append(len(Z[0]))
    H={}
    L=empty()
    for chi in [0,1,4,5]:
        H[chi]={}
        for w in [0]+freq:
            for reim in ([0] if w==0 else [0,1]):
                H[chi][w,reim]=empty()
    for typ,w,re,im in items:
        q0,b,idx=re;d=len(q0[0])
        m=empty(d if not w else d*2)
        m[idx,:d,:d]=q0
        if w:
            x,y,q=im;m[idx,d:,d:]=q0;m[q,d:,:d]=x;m[q,:d,d:]=-x
        add(m)
        if typ==-1:
            L[idx]=b;continue
        group=[(typ,ii)] if typ%4==0 else [(typ,ii),(typ+1,r12),(typ+2,act([3,2,1]))]
        for ix,(_,b,t0) in enumerate((re,im)):
            if t0 is None or not len(b):continue
            for a,T0 in group:
                V0=(T0@b@T0.T).reshape(len(b),4,4,4,4).swapaxes(2,3).reshape(len(b),16,16)
                for chi in H:H[chi][w,ix][t0]-=chars[chi,a]*V0
    l=L.reshape(n+1,4,4,4,4).trace(axis1=1,axis2=3).reshape(n+1,16)
    H[0][0,0][0]+=np.outer(t,t)
    H[0][0,0][n]-=G*(np.outer(t,h)+np.outer(h,t))/2
    H[0][0,0]-=(t[None,:,None]*l[:,None,:]+t[None,None,:]*l[:,:,None])/2
    forms=[]
    for chi in H:
        y=v[chi]-2*A4
        H[chi][0,0][n]-=2*eta[chi]*np.outer(y,y)
        C=W[chi]@L@W[chi];D=F@C@F
        # A nonzero dual character is fixed by transposition of the labels having value -1.
        sub=None if chi%4==0 else act([3,2,1])
        if chi==0:
            M0=C+sum(z for (f,j),z in H[chi].items() if j==0)
            for z in reps(sub,1):
                u=z[0];add(u.T@M0@u)
        for z in reps(sub,0,v[chi]):
            u=z[0]
            forms.append((len(u.T),packfield(u.T@C@u),packfield(u.T@D@u),{k:packfield(u.T@zz@u) for k,zz in H[chi].items()}))
    def make(ts):
        mats=rows[:];s=dims[:]
        for theta in ts:
            for sz,c,d,H0 in forms:
                a=(np.exp(theta)*c+np.exp(-theta)*d)/2
                for (w,b),p in H0.items():a+=(np.sin(w*theta) if b else np.cos(w*theta))*p
                a[abs(a)<1.e-11]=0
                mats.append(sp.csc_matrix(a));s.append(sz)
        return sp.vstack(mats,format='csc'),s
    return n,make
def go(freq,tag):
    n,make=buildcube(freq)
    ts=[0,.28,.54,.8,np.log(S/2),1.1,1.4,1.9,2.6,4.5]
    M,dims=make(ts)
    cs=[cb.PSDTriangleConeT(d) for d in dims]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-8;ss.max_iter=100
    print('start',freq,n,M.shape,M.nnz,flush=True)
    prob=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],-M[:,:n],M[:,-1].toarray().ravel(),cs,ss)
    sol=prob.solve()
    print('finish',freq,n,sol.status,sol.iterations,sol.obj_val,sol.obj_val-S,flush=True)
    np.savez('checks/pauli_'+tag+'.npz',freq=freq,x=sol.x)
if __name__=='__main__':
    w=np.pi/2/np.log(S/2)
    for tag in sys.argv[1:] or ['none','half']:go({'none':[],'half':[w],'low':[.5]}[tag],tag)

