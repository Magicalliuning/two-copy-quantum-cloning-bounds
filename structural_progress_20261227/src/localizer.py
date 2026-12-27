"""Physical inequalities for bounds on the singlet partial trace G.
When lambda I-G>=0 (or G-lambda I>=0), contractions with each positive
matrix of physical output products, and its conjugate, are nonnegative.
Finite numerical search. All rigorous claims require an independent check."""
from phase_dual import *
from itertools import product
from export_phase import gen
import json
def hmul(p,q):return (np.outer(p,q)+np.outer(q,p))/2
q=p-(V[0,0]+V[1,1])/2
def physical():
    eps=np.array([[0,1],[-1,0]])
    a=np.kron(eps.reshape(4,1),np.eye(2))
    z=np.kron(np.eye(2),eps.reshape(4,1))
    c=np.array([[(3 if i in (0,7) else 1)*int(i.bit_count()==j.bit_count()) for j in range(8)] for i in range(8)])
    return np.array([a@a.T,z@a.T+a@z.T,z@z.T,c],float).reshape(4,-1)
def small():
    return [np.array([[[1,0],[0,0]],[[0,1],[1,0]],[[0,0],[0,1]]],float),np.ones((1,1,1))]
def forms(vec):
    B=physical();Z=np.array([hmul(t,vec) for t in B])
    blocks=[]
    for a,b in [(Z,Z*0),(Z*0,Z)]:
        for U,sl in zip(small(),[slice(0,3),slice(3,4)]):blocks.append((U,a[sl],b[sl]))
    return blocks
def vector(pars):
    # Coefficients of I, G, E respectively.
    h,g,e=pars
    return p*h+q*g+(b/4)*e
def solve(name,pars,passes=1,save=False,freq=[1.]):
    n0,_=design(freq,True)
    n,make,eval0=phase_build(freq,True,forms(vector(pars)))
    assert n==n0+8
    if passes==1:ts=np.array([0,.32,.6,.79,.96,1.14,1.34,1.6,1.95,2.5,3.6,5.3])
    else:ts=np.array([0.,.22,.46,.70,.86,.96,1.1,1.25,1.5,1.8,2.1,2.6,3.2,4.,5.5,7.])
    grid=np.linspace(0,14,14001)
    for it in range(passes):
        Z,dims=make(ts)
        cs=[cb.PSDTriangleConeT(d) for d in dims]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1.e-8;ss.max_iter=90
        pr=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],-Z[:,:n],Z[:,n].toarray().ravel(),cs,ss)
        sol=pr.solve();x=np.array(sol.x)
        v=eval0(x,grid)
        ii=(v[:,1:-1]<v[:,:-2])&(v[:,1:-1]<v[:,2:])&(v[:,1:-1]<-3.e-7)
        nxt=np.unique(np.r_[ts,grid[np.where(ii)[1]+1]])
        print(name,pars,'step',it,sol.status,'target',x[0],'diff',x[0]-S,'min',v.min(),'pts',len(ts),'->',len(nxt),'multipliers',x[n0:].round(5).tolist(),flush=True)
        if v.min()>-1.2e-6 or len(nxt)==len(ts):break
        ts=nxt
    if save:
        file='checks/loc_'+name+'.npz'
        np.savez(file,x=x[:n0],freq=freq,ts=ts,pars=pars,loc=x[n0:])
        gen(file,'loc_'+name)
        file=Path('checks/loc_'+name+'.json')
        data=json.loads(file.read_text())
        data['ineq']=[int(round(a*10**6)) for a in pars]
        data['more']=data['ineq']
        d=np.array([1,0,1,1]*2)
        data['loc']=np.rint((x[n0:]+2.e-8*d)*10**11).astype(np.int64).tolist()
        file.write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':
    if sys.argv[1]=='trial':
        for a in [1.,1.1,.90,.85,1.2]:
            solve('upper'+str(a),[a,-1,0])
        for a in [.1,.2,.3,.4]:
            solve('lower'+str(a),[-a,1,0])
    else:solve(sys.argv[1],list(map(float,sys.argv[3:6])),int(sys.argv[2]),True)

