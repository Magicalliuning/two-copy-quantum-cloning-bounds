"""Integer proof of Hilbert-Schmidt moment supports for the singlet compression.
Calls the same continuous interval checker as the original phase inequality."""
from exact_phase import *
from exact_phase import _load_json_strict,system as base_system
if not __debug__:raise RuntimeError('run without -O')
def system(z,sign,err):
    A,w=base_system(z,sign,err)
    assert len(z['more'])==4 and all(type(v)==int for v in z['more'])
    a,b,c,d=z['more']
    y=[p0[i]-S0[0][i]-S0[3][i] for i in range(64)]
    assert sc%(16*10**6)==0
    W=sc//(16*10**6)
    X=A[0]
    for i in range(64):
        for j in range(64):
            X[i][j]-=W*(2*a*(p0[i]*y[j]+p0[j]*y[i])+4*b*y[i]*y[j]+c*(bb[i]*y[j]+bb[j]*y[i])+d*bb[i]*bb[j])
    assert X==transpose(X) and X==fl(X)
    for i,j in product(range(64),repeat=2):
        assert wt[i]==wt[j] or X[i][j]==0
        assert X[i][j]==(-1)**(pop[i]+pop[j])*X[63-i][63-j]
    return A,w
def check(z,err):
    assert type(z['unit']) is int and z['unit']==unit
    assert type(z['T'])==int and len(z['coef'])==3 and all(type(i)==int for i in z['coef'])
    verify_matrix(z['L'],32);m=posblocks(z['L'])
    for term in z['terms']:
        for tag in ['P','Q']:m=max(m,herm(term[tag+'r'],term[tag+'i']))
    print('multipliers PD max connected order',m,'T',Q(z['T'],unit),'coef',z['coef'],'more',z['more'],'err',err,flush=True)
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
    print('PASS uniform moment support',bound,'ceil 1e-7',-((-bound*10**7).__floor__()),flush=True)
    return bound
def main(path,err):
    return check(_load_json_strict(path),Q(err))
if __name__=='__main__':
    assert __debug__
    main(*sys.argv[1:])

