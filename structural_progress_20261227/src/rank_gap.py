"""Support bound for the loss through the two highest Takagi coordinates."""
from rank_cover import *
def crossterm():
    path=Path('cache/k2_cross.npy')
    if path.exists():return np.load(path)
    def at(x):
        _,M0=expandpair(x)
        return sum(u@M0[1,1]@u for u in V.reshape(4,64))
    d=np.array([at(x) for x in np.eye(len(vs))]);np.save(path,d)
    return d
def worker(a,d,l,h,eta,rate=1.,save=False):
    q=a.q
    u,v,w,r0,r1,v0,v1,c,y0,y1,f=q
    g0=(2*u-r0)-(1000/h)*d
    g1=(2*v-r1)*(1000/l)-d
    W=5.197
    h0=y0+c+eta*g0
    h1=y1+c+eta*g1
    a.q=q.copy()
    a.q[-1]=h0+rate*h1+(1-rate)*W*v
    sol=a.solve(l/1000,h/1000,0,0)
    a.q=q
    val=sol.z[0]
    print('gap',eta,'rate',rate,'val',val,'d',d@np.array(sol.x),'upper slope',(g0+rate*g1)@np.array(sol.x),'right offset',(h1-W*v)@np.array(sol.x),flush=True)
    if save and str(sol.status) in ('AlmostSolved','Solved'):
        H,B,y=packdual(sol,a.dims+[8]*4)
        np.savez(f'checks/k2gap_0_{l}_{h}.npz',lift=H,small=B,scalar=y,goal=val,primal=sol.x,eta=eta,rate=rate)
    return val
if __name__=='__main__':
    a=loadpair();d=crossterm()
    print('basis',a.base.shape,flush=True)
    for ll,hh in [(240,260),(270,290),(290,310),(310,330),(330,350),(350,370),(390,410),(420,440),(510,530),(690,710),(980,1000)]:
        worker(a,d,ll,hh,.01)

