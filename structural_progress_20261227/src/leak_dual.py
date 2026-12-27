"""Positive matrix multipliers for restrictions from the physical output projection."""
from spin_leak import *
from pathlib import Path
import json,time
groups6=[chain(restrict(j,s),j) for j in range(4) for s in [-1,1] if restrict(j,s).shape[1]]
def high(sign):
    return [chain(u,j) for j,u in enumerate(big6)] if sign>0 else base
# Multiplier labels: X,Y for the two Choi products, L for the output projector,
# T for optional spectral spread, U for the two real sides of the column Gram.
def plist(kind):
    items=[('P',u) for u in groups6]+[('Q',u) for u in groups6]+[('L',u) for u in T5]
    for sign in [1,-1]:
        if kind=='spread':items.extend([(('N',sign),u) for d,et,u in raw if et==sign])
        if kind!='flat':items.extend([(('U',sign),u) for u in high(sign)])
    return items
def unpack(x,items):
    B={'P':np.zeros((64,64)),'Q':np.zeros((64,64)),'L':np.zeros((32,32))}
    for s in [1,-1]:
        for name in ['N','U']:B[name,s]=np.zeros((64,64))
    mats=[]
    z=1
    for key,chain0 in items:
        d=chain0[0].shape[1];n=d*(d+1)//2
        i,j=np.tril_indices(d);q=np.zeros((d,d));q[i,j]=q[j,i]=x[z:z+n];z+=n
        if key[0]!='U':mats.append(q)
        if np.any(q):B[key]+=sum(u@q@u.T for u in chain0)
    assert z==len(x)
    return B,mats
def orig(B):
    p0,q0,l0=W.T@B['P']@W,B['Q'],R5.T@B['L']@R5
    def project(y,j):
        C,D=B[y,1],B[y,-1]
        V=(C+D+j*R@(C-D))/2
        if y=='U':V=-R@V
        return W.T@V@W
    return p0,q0,l0,[project('N',j) for j in [1,-1]],[project('U',j) for j in [1,-1]]
f_v=(np.outer(p,b)+np.outer(b,p))/2
f_r=sum(np.outer(V[i,j],V[j,i]) for i in range(2) for j in range(2))
sc=p[:,None]*p[None,:]
def slacks(x,items,kind,c,a=1.,ev=0.,em=0.,target=1.):
    B,mats=unpack(x,items)
    pi=W.T@B['P']@W; qi=B['Q'];l0=R5.T@B['L']@R5
    y=np.kron(I,B['L'])
    ell=l0.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
    D=x[0]*sc-(np.outer(p,ell)+np.outer(ell,p))/2-shape(pi)
    D-=target*(G*a+(ev+2*em)/4)*f_v
    C=target*(a*f_r-em*np.outer(b,b)/8)+shape(qi)
    for et in [1,-1]:
        H=W@(D-et*C@R)@W.T
        if kind=='flat':
            H+=c*y
        else:
            N,U=B['N',et],B['U',et]
            for sign in [-1,1]:
                Z=y+N+sign*U
                for basis in high(et):
                    u=basis[0];mats.append(u.T@Z@u)
            H+=(U@F+F@U)/2-c*N
        for d,sgn,us in raw:
            if et==sgn:
                t=us[0];mats.append(t.T@H@t)
    return mats
def probdata(kind,c):
    items=plist(kind)
    n=1+sum(len(Z[0].T)*(1+len(Z[0].T))//2 for _,Z in items)
    pr=lambda x:np.concatenate([pack(y) for y in x])
    A=np.array([-pr(slacks(x,items,kind,c,target=0.)) for x in np.eye(n)]).T
    A[np.abs(A)<2e-11]=0.
    sink=lambda **kw:slacks(np.zeros(n),items,kind,c,**kw)
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10;ss.max_iter=150
    cv=sp.csc_matrix((n,n));M=sp.csc_matrix(A);obj=np.eye(n)[0]
    cs=[cb.PSDTriangleConeT(len(u)) for u in sink()]
    def run(name=None,**kw):
        prob=cb.DefaultSolver(cv,obj,M,pr(sink(**kw)),cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        lb=min(np.linalg.eigvalsh(m)[0] for m in slacks(x,items,kind,c,**kw))
        print('physical',kind,'factor',c,'size',n,'status',sol.status,sol.iterations,kw,'value',x[0],'negative',lb,flush=True)
        if name:
            B,m=unpack(x,items);pi,qi,l,nn,uu=orig(B)
            np.savez('checks/'+name+'.npz',P=pi,Q=qi,L=l,N=nn,U=uu,x=x,c=c,T=x[0],kind=kind)
        return x[0]
    return run
if __name__=='__main__':
    print('projector multipliers',flush=True)
    for word in (sys.argv[1:] or ['flat1','free','spread1.12','spread1.25','spread1.5']):
        kind=word.rstrip('0123456789.');c=float(word[len(kind):] or 1.)
        run=probdata(kind,c);run('proj_'+word)

