"""Rank two in the fixed Takagi basis using physical Choi matrices only."""
from spin_relax import *
import itertools,sys
# real weights (00,01,10,11) for the symmetric and skew residual offdiagonals
R0=np.array([[1.,0,0,0],[0,0,0,1],[0,1,1,0],[0,1,-1,0]])
# columns span spin, residual-transpose parity and coherent phase sectors
def setup(dual=False):
    aa=[]
    for j in range(4):
        for diag,parity in itertools.product([True,False],[-1,1]):
            bb=[];d=0
            for z in ([0,1] if diag else [2,3]):
                sign=parity*(-1 if z==3 else 1)
                D0=None if dual else (kill if diag else np.vstack([kill,p]))@W.T
                U=restrict(j,sign,D0)
                if not U.shape[1]:continue
                V0=chain(U,j)
                if not dual:V0=[W.T@v for v in V0]
                bb.append((d,d+U.shape[1],z,V0));d+=U.shape[1]
            if d:aa.append((d,j,bb))
    return aa
blocks=setup();outside=setup(True)
vs=[(q,i,j) for q,(d,*_) in enumerate(blocks) for i,j in combinations_with_replacement(range(d),2)]
def expandpair(x):
    mm=[np.zeros((d,d)) for d,_,__ in blocks]
    for a,(q,i,j) in zip(x,vs):mm[q][i,j]=mm[q][j,i]=a
    G0=np.zeros((4,4,64,64))
    for mat,(d,j,U) in zip(mm,blocks):
        for l,h,idx,A in U:
            for b0,e1,jdx,B0 in U:
                q=mat[l:h,b0:e1]
                if np.any(q):G0[idx,jdx]+=sum(a@q@b.T for a,b in zip(A,B0))
    G0=(R0.T@G0.reshape(4,-1)).reshape(4,4,64,64)
    G0=np.swapaxes((R0.T@G0.swapaxes(0,1).reshape(4,-1)).reshape(4,4,64,64),0,1)
    return mm,G0
def constraints(M,mm):
    for t in [0,1]:
        Y=np.zeros_like(M)
        for i,j,k,l in itertools.product(range(2),repeat=4):
            if (i+j+k+l)%2:continue
            Y[2*i+k,2*j+l]=shape(F@M[2*j+i,2*k+l]) if t else W@shape(M[2*i+j,2*k+l])@W.T
        Z=(R0@Y.reshape(4,-1)).reshape(4,4,64,64)
        Z=(R0@Z.swapaxes(0,1).reshape(4,-1)).reshape(4,4,64,64).swapaxes(0,1)
        for d,j,U in outside:
            O=np.zeros((d,d))
            for l,h,i,A in U:
                for u,v,k,B0 in U:
                    O[l:h,u:v]=A[0].T@Z[i,k]@B0[0]
            mm.append(O)
def par(M):
    x0,x1,w=[p@M[i,j]@p for i,j in ((0,0),(3,3),(0,3))]
    f0,f1=[sum(u@M[i,i]@u for u in V.reshape(4,64)) for i in (0,3)]
    v0,v1=[p@M[i,i]@b/4 for i in (0,3)]
    c=sum(u@M[2,1]@u for u in V.reshape(4,64))
    y0,y1=f0+4*G*v0,f1+4*G*v1
    return np.array([x0,x1,w,f0,f1,v0,v1,c,y0,y1,y0+y1+2*c])
def make(x,left,right,top=0,debug=False):
    mm,M=expandpair(x)
    constraints(M,mm)
    z=par(M);u,v,w,r0,r1,v0,v1,c,y0,y1,f=z
    if debug:print('x^2,w,r,v,c,f_i,f:',z,'ratio',np.sqrt(v/u),flush=True)
    ss=[(left+right)*w-v-left*right*u]
    # Test x2-left*x1 and right*x1-x2 against the two positive Choi diagonals
    for t in [0,3]:
        mm.extend([(p@(M[3,t]-left*M[0,t])).reshape(8,8),
                   (p@(right*M[0,t]-M[3,t])).reshape(8,8)])
    if top:
        ss.extend([y0+c-S*u,y1+c-S*v])
    if top>1:
        ss.extend([2*u-r0-c/right,2*v-r1-left*c])
    for a in ss:mm.append(np.array([[a]]))
    if debug:
        print('primal minimum',min(np.linalg.eigvalsh(h)[0] for h in mm))
    return mm,u+v,f
def solvepair(left,right,top=0,save=False):
    n=len(vs)
    data=[make(y,left,right,top) for y in np.eye(n)]
    mm,T,ff=zip(*data)
    A=np.array([np.concatenate(([T[i]],*[-pack(z) for z in mm[i]])) for i in range(n)]).T
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-9;ss.max_iter=120
    A[abs(A)<1e-11]=0.
    prob=cb.DefaultSolver(sp.csc_matrix((n,n)),-np.array(ff),sp.csc_matrix(A),bb,cs,ss)
    sol=prob.solve();x=np.array(sol.x)
    print('rank2',n,'lo,hi,top',left,right,top,'status',sol.status,sol.iterations,-sol.obj_val,sol.z[0],flush=True)
    if save:np.savez(f'checks/rankpair_{left}_{right}_{top}.npz',x=x,dual=sol.z)
    if np.isfinite(sol.obj_val):make(x,left,right,top,True)
    return sol
def samplepair():
    from adversary import qr,rand,joint
    rng=np.random.default_rng(34987)
    for j in range(12):
        x=np.array([1.,rng.uniform(.3,.9)]);x/=np.linalg.norm(x)
        A=qr(rand(rng,(16,4),j%2))
        Z=A.reshape(4,4,2,2).transpose(2,0,1,3)[::-1].copy()*np.sqrt(x)
        Z[1]*=-1
        Z=Z.reshape(8,4,2)
        E=(Z.conj().transpose(0,2,1)[:,None]@Z[None,:]).reshape(64,4).T
        M=(E.conj()[:,None,:,None]*E[None,:,None,:]).real
        for i in (0,3):M[i,1:3]=0;M[1:3,i]=0
        a=par(M);f=joint(A,np.diag(x),der=False)[0]
        assert abs(f-a[-1])<1e-10
        mm=[];constraints(M,mm)
        assert min(np.linalg.eigvalsh(a)[0] for a in mm)>-1e-10
    print('PASS 12 physical rank two sample contractions',flush=True)
if __name__=='__main__':
    samplepair()
    print('dims support', [d for d,_,__ in blocks],'out',[d for d,_,__ in outside],flush=True)
    if len(sys.argv)>1:solvepair(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),True)
    else:
        for l,h,a in [(.24,1.,0),(.24,.5,2),(.5,1.,2)]:solvepair(l,h,a,True)
