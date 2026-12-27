"""Affine bounds for physical mixed moments. Candidate generation only."""
from leak_dual import *
def sym(a,b):return (np.outer(a,b)+np.outer(b,a))/2
q=p-(V[0,0]+V[1,1])/2
E=b/4
z=q-p/2
Y0=[sym(p,z),sym(E,z),sym(p,E),sym(q,q),sym(E,E),sym(z,z)]
def model():
    items=plist('free')
    n=1+sum(len(Z[0].T)*(len(Z[0].T)+1)//2 for _,Z in items)
    def sl(x,eta=0.,target=1.,save=False):
        B,m=unpack(x[:n],items)
        pi=W.T@B['P']@W;qi=B['Q'];l=R5.T@B['L']@R5
        y=np.kron(I,B['L'])
        el=l.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
        D=x[0]*sc-(np.outer(p,el)+np.outer(el,p))/2-shape(pi)-target*(G+eta/2)*f_v
        C=target*(f_r-eta*np.outer(b,b)/8)+shape(qi)
        for a,h in zip(x[n:],Y0):D-=a*h
        if save:
            pi,qi,l,nn,uu=orig(B)
            return dict(P=pi,Q=qi,L=l,U=uu,T=x[0],eta=eta,weights=x[n:])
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
    A=np.array([-pr(sl(x,target=0)) for x in np.eye(n+len(Y0))]).T
    A[abs(A)<2e-11]=0.
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10;ss.max_iter=140
    M=A
    cs=[cb.PSDTriangleConeT(len(u)) for u in sl(np.zeros(n))]
    def solve(name,L,eta=0.,w=None,goal=None):
        # Last variables denote unconstrained physical moment coefficients.
        L=np.array(L,float).reshape(-1,len(Y0))
        T=sp.block_diag([np.eye(n),L.T]).toarray()
        N=T.shape[1]
        a=np.zeros(n+len(Y0))
        if w is not None:a[n:n+len(w)]=w
        obj=np.eye(N)[0]
        if goal is not None:obj[n:]=goal
        prob=cb.DefaultSolver(sp.csc_matrix((N,N)),obj,sp.csc_matrix(M@T),pr(sl(a,eta)),cs,ss)
        sol=prob.solve();x=a+T@sol.x
        print('cov',name,eta,sol.status,sol.iterations,x[0],'gap',x[0]-S,'min',min(np.linalg.eigvalsh(t)[0] for t in sl(x,eta)),'weights',x[n:],flush=True)
        if name:np.savez('checks/cov_'+name+'.npz',**sl(x,eta,save=True))
    return solve
if __name__=='__main__':
    run=model()
    run('free',np.eye(6)[:2])
    for c in [.5,.75,1.,1.25,1.5,2.]:run('c'+str(round(c*100)),[[-1,c,0,0,0,0]])
    run('em',np.eye(6)[:2],.1)
    run('ve',[[-1,1,0,0,0,0],[0,0,-1,0,1,0]])

