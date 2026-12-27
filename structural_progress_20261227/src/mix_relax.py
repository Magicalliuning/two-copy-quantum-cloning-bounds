"""Finite conic exploration with weighted transmission coherence. No proof."""
from leak_dual import *
def coherence():
    PP=b.reshape(8,8)/2
    tau=[np.array([[0,1],[1,0]]),np.array([[0,1],[-1,0]]),np.array([[1,0],[0,-1]])]
    Z=np.array([(PP@np.kron(m,np.eye(4))@(np.eye(8)-PP)).ravel() for m in tau])
    return (Z.T@Z+F@Z.T@Z@F)/8
def run():
    items=plist('free');n=1+sum(len(Z[0].T)*(len(Z[0].T)+1)//2 for _,Z in items)
    Z=coherence();V=np.outer(b,b)/16
    def sl(x,eta=0.,costD=0.,costH=0.,costB=0.,target=1.):
        B,m=unpack(x,items)
        pi=W.T@B['P']@W;qi=B['Q'];l=R5.T@B['L']@R5
        y=np.kron(I,B['L'])+target*(costB*(W@Z@W.T)-costD*(W@V@W.T))
        el=l.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
        D=x[0]*sc-(np.outer(p,el)+np.outer(el,p))/2-shape(pi)-target*((G+eta/2-costD/4)*f_v-costH*Z)
        C=target*(f_r-eta*np.outer(b,b)/8)+shape(qi)
        for et in [1,-1]:
            H=W@(D-et*C@R)@W.T
            U=B['U',et]
            for sign in [-1,1]:
                for basis in high(et):
                    t=basis[0];m.append(t.T@(y+sign*U)@t)
            H+=(U@F+F@U)/2
            for d,sgn,us in raw:
                if et==sgn:
                    t=us[0];m.append(t.T@H@t)
        return m
    pr=lambda a:np.concatenate([pack(k) for k in a])
    A=np.array([-pr(sl(x,target=0)) for x in np.eye(n)]).T
    A[abs(A)<2e-11]=0.
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=5e-10;ss.max_iter=140
    cv=sp.csc_matrix((n,n));M=sp.csc_matrix(A);obj=np.eye(n)[0]
    cs=[cb.PSDTriangleConeT(len(u)) for u in sl(np.zeros(n))]
    for h,d,f,y in [(0,0,0,0),(0,1,0,0),(0,50,0,0),(0,500,0,0),(0,0,3,0),(0,0,100,0),(.05,20,20,20),(0,0,0,50),(0,200,30,60)]:
        z=(h,d,f,y)
        prob=cb.DefaultSolver(cv,obj,M,pr(sl(np.zeros(n),*z)),cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        print('penalty',z,sol.status,sol.iterations,x[0],'gap',x[0]-S,'min',min(np.linalg.eigvalsh(t)[0] for t in sl(x,*z)),'height',abs(x).max(),flush=True)
if __name__=='__main__':run()

