"""Directed integer certificates involving commutators with the Takagi spectrum."""
from exact_phase import *
from exact_phase import _load_json_strict,system as base_system
from port_certificate import lo
if not __debug__:raise RuntimeError('run without -O')
def units(z):
    assert z['kind'] in ('G','R','spin','C')
    if z['kind']=='C':return [[4*int(i==j) for j in range(64)] for i in range(64)]
    G=[p0[i]-S0[0][i]-S0[3][i] for i in range(64)]
    # 4 times one of: covariance of partial trace, full block norm, or
    # traceless 2x2 block norm. The last is a sum of squares by construction.
    def entry(i,j):
        if z['kind']=='G':return G[i]*G[j]
        a=4*sum(r[i]*r[j] for r in S0)
        if z['kind']=='R':return a
        return a-2*(S0[0][i]+S0[3][i])*(S0[0][j]+S0[3][j])
    return [[entry(i,j) for j in range(64)] for i in range(64)]
def system(z,sign,err):
    H,w=base_system(z,sign,err)
    assert len(z['more'])==1 and type(z['more'][0])==int and z['more'][0]>0
    assert sc%(4*10**6)==0
    D=scaled(z['more'][0]*(sc//(4*10**6)),units(z))
    assert D==transpose(D) and fl(D)==D
    for i,j in product(range(64),repeat=2):
        assert wt[i]==wt[j] or D[i][j]==0
        assert D[i][j]==(-1)**(pop[i]+pop[j])*D[63-i][63-j]
    for j,t in enumerate([-2,1,1]):H[j]=sumat(H[j],D,t)
    return H,w
def check(z,err):
    assert type(z['unit']) is int and z['unit']==unit
    assert type(z['T'])==int and z['coef']==[1000000,0,0]
    verify_matrix(z['L'],32);m=posblocks(z['L'])
    for term in z['terms']:
        for tag in ['P','Q']:m=max(m,herm(term[tag+'r'],term[tag+'i']))
    print('PD max order',m,'T',Q(z['T'],unit),'coef',z['coef'],z['kind'],z['more'],'err',err,flush=True)
    packets=[]
    for sign in [1,-1]:
        mats,freq=system(z,sign,err)
        diag=atzero(mats)
        for H in split(sign,True):assert pos(pinch(diag,H)),('diagonal',sign,len(H))
        for H in split(sign,False):
            blocks=[pinch(A,H) for A in mats]
            assert pos(atzero(blocks)),('origin',sign,len(H))
            packets.append((sign,blocks))
    continuum(packets,freq)
    a=Q(z['more'][0],10**6);bound=Q(z['T'],unit)+8*err
    assert bound<lo
    print('PASS f -',a,'* C_'+z['kind'],'<=',bound,'ceil 1e-7',-((-bound*10**7).__floor__()),'squared norm floor 1e-8',int((lo-bound)*10**8/a),flush=True)
if __name__=='__main__':check(_load_json_strict(sys.argv[1]),Q(sys.argv[2]))

