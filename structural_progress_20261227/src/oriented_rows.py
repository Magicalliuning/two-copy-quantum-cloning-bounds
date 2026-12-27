"""Diagnostic: two isometry constraints plus scalar moment hypotheses
appropriate for a common product-controlled basis and a diagonal state."""
import double_slot as ds
from double_slot import *
from mix_relax import coherence
def sym(a,b):return (np.outer(a,b)+np.outer(b,a))/2
def extras():
    q=p-(V[0,0]+V[1,1])/2
    E=b/4
    c=coherence()
    z=np.zeros((64,64))
    # The last form is emitted for a diagonal state only.
    return [(sym(p,q-p/2),z),(sym(E,q-p/2),z),(sym(E,E),-sym(E,E)),(c+sym(E,E)-sym(p,E),z)]
def trial():
    items=plist('free')
    n1=1+sum(len(Z[0].T)*(len(Z[0].T)+1)//2 for _,Z in items)
    n=n1+26
    def sl(x,eta=0.,target=1.,save=False):
        B,m=unpack(x[:n1],items)
        w=n1;L1=0.
        for chain0 in T5:
            d=len(chain0[0].T);i,j=np.tril_indices(d);a=len(i)
            t=np.zeros((d,d));t[i,j]=t[j,i]=x[w:w+a];w+=a
            L1=L1+sum(t0@t@t0.T for t0 in chain0)
            m.append(t)
        assert w==n
        pi=W.T@B['P']@W;qi=B['Q'];l=R5.T@(B['L']+L1)@R5
        y=np.kron(I,B['L'])+M0@np.kron(I,L1)@M0
        el=l.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
        D=x[0]*sc-(np.outer(p,el)+np.outer(el,p))/2-shape(pi)-target*(G+eta/2)*f_v
        C=target*(f_r-eta*np.outer(b,b)/8)+shape(qi)
        for a,(hd,qd) in zip(x[n:],extras()):D-=a*hd;C+=a*qd
        if save:
            pi,qi,l,nn,uu=orig(B)
            return dict(P=pi,Q=qi,L=l,D=R5.T@L1@R5,U=uu,T=x[0],eta=eta,weights=x[n:])
        for et in [1,-1]:
            H=W@(D-et*C@R)@W.T;U=B['U',et]
            for sign in [-1,1]:
                for basis in high(et):
                    t=basis[0];m.append(t.T@(y+sign*U)@t)
            H+=(U@F+F@U)/2
            for d,sgn,us in raw:
                if et==sgn:
                    t=us[0];m.append(t.T@H@t)
        return m
    pr=lambda a:np.concatenate([pack(k) for k in a])
    A=np.array([-pr(sl(x,target=0)) for x in np.eye(n+4)]).T
    A[abs(A)<2e-11]=0.
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=3e-10;ss.max_iter=140
    M=sp.csc_matrix(A)
    cs=[cb.PSDTriangleConeT(len(u)) for u in sl(np.zeros(n))]
    for cnt in [1,2,3,4]:
        N=n+cnt
        for h in ([0.,.05] if cnt==4 else [0.]):
            prob=cb.DefaultSolver(sp.csc_matrix((N,N)),np.eye(N)[0],M[:,:N],pr(sl(np.zeros(N),h)),cs,ss)
            sol=prob.solve();x=np.array(sol.x)
            print('oriented',cnt,h,sol.status,sol.iterations,x[0],'gap',x[0]-S,'min',min(np.linalg.eigvalsh(t)[0] for t in sl(x,h)),'weights',x[n:],flush=True)
            np.savez('checks/oriented_'+str(cnt)+'_'+str(round(100*h))+'.npz',**sl(x,h,save=True))
if __name__=='__main__':trial()

