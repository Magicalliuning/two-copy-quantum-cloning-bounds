"""Exact independent check of conditional singlet bounds on the active support.
The solver basis is not needed here. Positive matrices give a valid inequality
only under the stated condition a I + g G + e K* K >= 0.
"""
from exact_phase import *
from exact_phase import _load_json_strict,system as base_system
import copy
if not __debug__:raise RuntimeError('run without -O')
def matrix(v):
    assert len(v)==4
    a,b,c,d=v
    assert a>0 and c>0 and a*c>b*b and d>0
    L=[[0]*2 for i in range(8)]
    R=[[0]*2 for i in range(8)]
    for j in (0,1):
        L[2+j][j]=1;L[4+j][j]=-1
        R[4*j+1][j]=1;R[4*j+2][j]=-1
    def entry(i,j):
        z=d*int(i.bit_count()==j.bit_count())*(3 if i==0 or i==7 else 1)
        for m in (0,1):
            u,t=L[i][m],R[i][m];r,s=L[j][m],R[j][m]
            z+=a*u*r+b*(u*s+t*r)+c*t*s
        return z
    D=[[entry(i,j) for j in range(8)] for i in range(8)]
    assert D==transpose(D) and pos(D)
    return sum(D,[])
def system(z,sign,err):
    A,freq=base_system(z,sign,err)
    assert len(z['ineq'])==3 and len(z['loc'])==8
    assert all(type(i)==int for i in z['ineq']+z['loc'])
    a,g0,e=z['ineq']
    L,R=matrix(z['loc'][:4]),matrix(z['loc'][4:])
    D=[a+sign*b for a,b in zip(L,R)]
    v=[2*a*p0[i]+2*g0*(p0[i]-S0[0][i]-S0[3][i])+e*bb[i] for i in range(64)]
    assert sc%(8*unit*10**6)==0
    scale=sc//(8*unit*10**6)
    H=A[0]
    for i in range(64):
        for j in range(64):H[i][j]-=scale*(v[i]*D[j]+v[j]*D[i])
    assert H==transpose(H) and H==fl(H)
    for i,j in product(range(64),repeat=2):
        assert wt[i]==wt[j] or H[i][j]==0
        assert H[i][j]==(-1)**(pop[i]+pop[j])*H[63-i][63-j]
    return A,freq
def check(z,err,verbose=True):
    assert type(z['unit']) is int and z['unit']==unit
    assert type(z['T'])==int and z['coef']==[1000000,0,0]
    verify_matrix(z['L'],32);m=posblocks(z['L'])
    for term in z['terms']:
        for tag in ['P','Q']:m=max(m,herm(term[tag+'r'],term[tag+'i']))
    if verbose:print('PD order up to',m,'T',Q(z['T'],unit),'coef',z['coef'],'ineq',z['ineq'],'err',err,flush=True)
    packets=[]
    for sign in [1,-1]:
        mats,freq=system(z,sign,err)
        diag=atzero(mats)
        for H in split(sign,True):assert pos(pinch(diag,H)),('diagonal',sign,len(H))
        off=split(sign,False)
        for H in off:
            blocks=[pinch(A,H) for A in mats]
            assert pos(atzero(blocks)),('origin',sign,len(H))
            packets.append((sign,blocks))
    continuum(packets,freq)
    bound=Q(z['T'],unit)+8*err
    from port_certificate import lo
    assert bound<lo
    print('PASS conditional f upper',bound,'ceil 1e-7',-((-bound*10**7).__floor__()),'gap floor 1e-9',int((lo-bound)*10**9),flush=True)
    return bound
def main(file,err):
    d=_load_json_strict(file)
    # Match phase_audit's optional objective metadata.
    assert 'more' in d and d['more']==d['ineq']
    check(d,Q(err))
    for i,fn in enumerate((lambda v:v['loc'].__setitem__(0,-1),lambda v:v['loc'].__setitem__(7,-1),
                           lambda v:v.update(T=v['T']-v['unit']),lambda v:v.update(ineq=[1000000,0,0]))):
        v=copy.deepcopy(d);fn(v)
        try:check(v,Q(err),False)
        except AssertionError:print('tamper rejected',i,flush=True)
        else:raise AssertionError(('tamper accepted',i))
    print('PASS all four localizer negative controls',flush=True)
if __name__=='__main__':main(*sys.argv[1:])

