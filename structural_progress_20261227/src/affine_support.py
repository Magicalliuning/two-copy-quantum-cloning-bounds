if not __debug__: raise RuntimeError('run without -O')
"""Exact rational covering of every possible least-squares slope.
Each supporting plane must also be checked by exact_moment.py, as in
affine_batch.sh. The present script checks its parameters and run receipts.
"""
from itertools import product,combinations
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from port_certificate import lo
from phase_support import plane
from moment_support import bound
from exact_phase import _load_json_strict
import sys
if not __debug__:raise RuntimeError('run without -O')
def down(x):
    assert x>=0
    a=Q(isqrt(int(x*10**20)),10**10)
    assert a*a<=x<(a+Q(1,10**10))**2
    return a
def short(x):
    n=x.numerator*10**9//x.denominator
    return ('-' if n<0 else '')+str(abs(n)//10**9)+'.'+str(abs(n)%10**9).zfill(9)
def support(tag):
    file=Path('checks')/('moment_'+tag+'.json')
    o=_load_json_strict(file)
    u=o['unit'];assert u==10**11
    c=o['coef'];m=o['more']
    assert all(type(v)==int for v in c+m+[o['T']]) and c[0]==10**6 and c[2]==0 and len(m)==4
    retry=Path('logs/exact_moment_'+tag+'_retry.log')
    f=retry if retry.is_file() else Path('logs/exact_moment_'+tag+'.log')
    e=Q(1,10000) if retry.is_file() else Q(1,100000 if tag in ('ev92','lowmix','n17l') else 40000)
    text=f.read_text()
    B=Q(o['T'],u)+8*e
    assert ('PASS uniform moment support '+str(B)+' ceil') in text and ('err '+str(e)) in text
    audit=Path('logs/audit_moment_'+tag+'.log').read_text()
    assert 'PASS phase audit '+str(file)+' gates 72 ' in audit
    if tag=='gup':
        assert c[1]==0 and m==[-270000,300000,0,0]
        Y=(B-lo)*Q(10,3)
        print('upper G plane',B,'nu_G <',short(Y+Q('.45')**2+Q('1e-9')),flush=True)
        return Y
    if tag=='lowmix':
        assert c[1]==-400000 and m==[-100000,0,0,0]
        limit=(lo-B)*Q(5,2)
        print('joint mean plane',B,'v+.25t >',short(limit),flush=True)
        return limit
    q=Q(-m[3],10**6);assert q>0
    a=Q(c[1],2*10**6)/q;b=Q(m[2],2*10**6)/q
    assert Q(m[0],10**6)==-2*q*a*b and Q(m[1],10**6)==-q*b*b
    d=(lo-B)/q+a*a
    assert d>0
    print(tag,'a',a,'b',b,'q',q,'epsilon',e,'upper',B,'distance sq >',short(d),flush=True)
    return b,a,d
def baseline():
    U=plane('vhi','3/1000000',Q(1,2),1,0)
    L=plane('vlo','3/2000000',Q(4,5),-1,0)
    assert plane('mhi','3/1000000',Q(3,2),0,1)-Q(3,2)*lo<Q('.17608')
    vl=Q(4,5)*lo-L;vu=U-lo/2
    tl=(lo-bound('t18',Q('-.18'),0))/Q('.18')
    tu=(bound('thi',Q('.15'),0)-lo)/Q('.15')
    v25=bound('v25',Q('.25'),Q('-.45'))
    gap=(2-lo+16*vu/(lo-1))/4
    # Monotonicity of f - 16 v/(s-1); keep v below its separate upper bound.
    Z=(lo-v25)/Q('.45')
    assert 0<tl<Q('.37')<tu<1 and Q('0.5')<vl<vu<1
    lower=Q('.08741142')
    for t in (tl,Q('.37'),tu):
        assert max(Z+Q(5,9)*t,t-gap)-t*t>lower
    assert min(Z+Q(5,9)*t-t*t for t in (tl,Q('.37')))>lower
    assert min(t-gap-t*t for t in (Q('.37'),tu))>lower
    return vl,vu,tl,tu,lower,Z,gap
def lower_mean(data,b,vl,vu,tl,tu):
    # Lower envelope of the upper hull of equal-curvature parabolas.
    L=min(vl-b*tl,vl-b*tu);H=max(vu-b*tl,vu-b*tu)
    check=[L,H]
    for (a,d),(c,e) in combinations(data,2):
        if a==c:continue
        w=(a*a-c*c+e-d)/(2*(a-c))
        if L<w<H:check.append(w)
    return min(max(d-(x-a)**2 for a,d in data) for x in check)
def cover(Y,rows,B,delta,verbose=0):
    vl,vu,tl,tu,lower,Z,gap,*mode=B
    offset=delta if mode and mode[0] else Q(0)
    if len(mode)>1:
        limit=mode[1]
        vl=max(vl,limit-tu/4);tl=max(tl,4*(limit-vu))
        if vl>=vu or tl>=tu:return True,[],[]
    u=vl*(1-vl)
    # Both quadratics are concave, so use endpoint minima for lower bounds.
    gmin=max(lower,min(t-gap-t*t for t in (tl,tu)),min(Z+Q(5,9)*t-t*t for t in (tl,tu)))
    t0=max(tl,min(tu,Q('.45')))
    gmax=Y+Q('.9')*t0-t0*t0
    if gmin>=gmax:return True,[],[]
    assert 0<=offset<gmin
    # The minimizing slope of H(b)-delta-offset*b^2 equals
    # cov/(nu_G-offset). Use physical Cauchy-Schwarz before the shift.
    u=u*gmin/(gmin-offset)
    gmin-=offset;gmax-=offset
    maxs=down(u/gmin)+Q(1,10**10)
    assert maxs*maxs*gmin>=u
    intervals=[]
    for b,pts in rows.items():
        L=lower_mean(pts,b,vl,vu,tl,tu)
        if not b:L=max(L,vu*(1-vu)-Q('.08804'))
        if verbose:print('slope',b,'uniform H >',short(L),flush=True)
        dd=L-delta-offset*b*b
        if dd<=0:continue
        radius=down(dd/gmax);ratio=down(dd/u)
        start,end=b-radius,b+radius
        if b!=0:
            low=abs(b)/(1+ratio)
            high=abs(b)/(1-ratio) if ratio<1 else max(maxs,abs(b))
            if b<0:low,high=-high,-low
            start=min(start,low);end=max(end,high)
        intervals.append((start,end,b))
    right=-maxs;gaps=[];used=[]
    for l,r,b in sorted(intervals):
        if l>maxs:break
        if r<=right:continue
        if l>right:gaps.append((right,l))
        right=r;used.append(b)
        if verbose>1:print('interval',b,'from',short(l),'to',short(r),flush=True)
        if right>=maxs:break
    if right<maxs:gaps.append((right,maxs))
    return not gaps,gaps,used
def split(Y,rows,B,delta,depth):
    ok,gaps,used=cover(Y,rows,B,delta)
    if ok:return (1,0,len(used),[])
    if not depth:return (1,1,0,[(*B[:4],gaps[0])])
    vl,vu,tl,tu,*rest=B
    if 7*(vu-vl)>tu-tl:
        mid=(vl+vu)/2
        children=[(vl,mid,tl,tu,*rest),(mid,vu,tl,tu,*rest)]
    else:
        mid=(tl+tu)/2
        children=[(vl,vu,tl,mid,*rest),(vl,vu,mid,tu,*rest)]
    a,b=[split(Y,rows,X,delta,depth-1) for X in children]
    return (a[0]+b[0],a[1]+b[1],max(a[2],b[2]),(a[3]+b[3])[:10])
def run(Y,rows,delta,depth,verify=True,matrix=False,joint=None):
    B=baseline()+(matrix,)
    if joint is not None:B=B+(joint,)
    ok,gaps,_=cover(Y,rows,B,delta,2)
    print('initial gaps',[(short(l),short(r))for l,r in gaps],flush=True)
    total,bad,n,witness=split(Y,rows,B,delta,depth)
    print('cover cells',total,'unresolved',bad,'largest chain',n,'depth limit',depth,flush=True)
    for vl,vu,tl,tu,(l,r) in witness:
        print('unresolved cells v,t,slope',*[short(x) for x in (vl,vu,tl,tu,l,r)],flush=True)
    if verify:
        assert not bad and delta>0
        print('PASS weighted distance squared from all affine functions >',delta,'strictly, all slopes and all intercepts',flush=True)
        if matrix:print('PASS full centered 2 by 2 Gram matrix strictly above',delta,'times the identity',flush=True)
    return bad
def main(argv):
    delta=Q(argv[0]);depth=int(argv[1]);tags=argv[2:]
    assert tags and len(set(tags))==len(tags) and 'ev92' in tags
    Y=support('gup')
    groups={}
    joint=support('lowmix') if 'lowmix' in tags else None
    for name in tags:
        if name in ('lowmix','--matrix'):continue
        b,a,d=support(name);groups.setdefault(b,[]).append((a,d))
    run(Y,groups,delta,depth,matrix='--matrix' in tags,joint=joint)
if __name__=='__main__':main(sys.argv[1:])
