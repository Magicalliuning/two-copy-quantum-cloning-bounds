"""No-float uniform bound on the top-two-column leakage functional."""
from exact_k2 import *
def verifygap():
    obj=load_json_strict('checks/k2gap.json');assert obj['unit']==unit
    prev=240;best=F(0)
    for z in obj['certs']:
        assert z['left']==prev
        val,big=create(z,gap=True)
        prev=z['right'];best=max(best,val)
        print('interval',z['left'],prev,'per mille; bound',val,'max connected order',big,flush=True)
    assert prev==1000 and best<F(5197042,10**6)
    print('eta=1/50 exact upper',best,'ceiling in 1e-9',-((-best*10**9).__floor__()))
    q=obj['certs'][0]
    negtest(lambda:create(q,51*unit//10,gap=True))
    negtest(lambda:create(dict(q,left=239),gap=True))
    print('PASS two-column inequality for x1/x0 in [0.24,1], two tamper tests')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    verifygap()

