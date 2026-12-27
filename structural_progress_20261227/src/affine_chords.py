"""Independent rational chord proof of a 2x2 Gram lower bound.
Only the proved original-coordinate phase bounds and scalar ranges are inputs.
No Schur slope or interval radii from affine_support.py are used here.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import sys,json
if not __debug__:raise RuntimeError("run without -O")
s=F('5.19704249929')
assert 5<s<6 and (s*s-2*s-17)*s+2<0
def data(name):
    def unique(p):
        d=dict(p);assert len(p)==len(d);return d
    def bad(z):raise ArithmeticError(z)
    d=json.loads(Path('checks/moment_'+name+'.json').read_bytes(),object_pairs_hook=unique,parse_float=bad,parse_constant=bad)
    a,v,m=d['coef'];r,y,h,j=d['more']
    assert all(type(n)is int for n in [a,v,m,r,y,h,j,d['unit'],d['T']])
    assert a==10**6 and m==0 and d['unit']==10**11
    retry=Path('logs/exact_moment_'+name+'_retry.log')
    f=retry if retry.exists() else Path('logs/exact_moment_'+name+'.log')
    e=F(1,10000) if retry.exists() else F(1,100000 if name in ('ev92','lowmix','n17l') else 40000)
    B=F(d['T'],d['unit'])+8*e
    text=f.read_text()
    assert 'PASS uniform moment support '+str(B)+' ceil' in text and 'err '+str(e) in text
    return B,v,r,y,h,j
def plane(tag):
    # f - q (j + b^2 y - 2 b h + 2 a b t - 2 a v) <= B
    B,v,r,y,h,j=data(tag)
    assert j<0
    a=F(-v,2*j);b=F(-h,2*j)
    assert r==2*j*a*b and y==j*b*b
    return b,a,a*a+(s-B)*F(10**6,-j),tag
def covers(cost,A,B):
    # cost < (sqrt(A)+sqrt(B))^2, entirely with rational comparisons.
    assert A>0 and B>0
    t=cost-A-B
    return t<=0 or t*t<4*A*B
def cell(ranges,rows,delta,cut):
    l,u,t,z=ranges
    if u+z/4<=cut:return 'empty'
    t=max(t,4*(cut-u))
    l=max(l,cut-z/4)
    assert F(1,2)<l<=u<1 and t<=z
    # g = Var_G-delta, e = Var_E-delta.
    x=max(t,min(z,F('.45')))
    U=F('.29455')-(x-F('.45'))**2-delta
    L=F('.08741')-delta
    V=l*(1-l)-delta
    assert 0<L<=U and V>0
    values={}
    for b,a,d,key in rows:
        gap=d-delta*(1+b*b)-max((i-a-b*j)**2 for i,j in product((l,u),(t,z)))
        if gap>0 and (b not in values or values[b][0]<gap):values[b]=(gap,key)
    e0=u*(1-u)-F('.08804')-delta
    if e0>0 and (0 not in values or values[0][0]<e0):values[F(0)]=(e0,'mass')
    paths={}
    for b in sorted(values):
        g,k=values[b]
        # Extend from b outwards using q((1+t)b), t>=0.
        tail=b!=0 and covers(V,g,L*b*b)
        if b<0 and tail:paths[b]=[k]
        for c in list(paths):
            if c>=b:continue
            if covers(U*(b-c)**2,values[c][0],g):
                if b not in paths or len(paths[c])+1<len(paths[b]):paths[b]=paths[c]+[k]
        if b>0 and tail and b in paths:return ','.join(paths[b])
    return None
def main(argv):
    delta=F(argv[0]);depth=int(argv[1])
    assert 0<delta<F('.01') and depth>=0
    tags=[z for z in argv[2:] if z!='--write']
    assert len(tags)==len(set(tags))
    cut=0
    B,v,r,y,h,j=data('gup')
    assert (v,r,y,h,j)==(0,-270000,300000,0,0)
    assert (B-s)*F(10,3)+F('.45')**2<F('.29455')
    if 'lowmix' in tags:
        B,v,r,y,h,j=data('lowmix')
        assert (v,r,y,h,j)==(-400000,-100000,0,0,0)
        cut=(s-B)*F(5,2)
        tags.remove('lowmix')
    rows=[plane(tag) for tag in tags]
    root=(F('.88677'),F('.95087'),F('.17863'),F('.65955'))
    cells=[];bad=[]
    def node(code,box):
        result=cell(box,rows,delta,cut)
        if result is not None:
            cells.append((code,*box,result))
            return
        if len(code)>=depth:
            bad.append((code,*box))
            return
        l,u,t,z=box
        # Different order from the least-squares slope proof.
        if len(code)%2==0:
            v0=(l+u)/2
            node(code+'0',(l,v0,t,z));node(code+'1',(v0,u,t,z))
        else:
            t0=(t+z)/2
            node(code+'0',(l,u,t,t0));node(code+'1',(l,u,t0,z))
    node('',root)
    print('shift',delta,'rational root lower bound',s,'joint cut',cut,'tested planes',len(rows))
    print('leaves',len(cells),'deepest',max((len(r[0]) for r in cells),default=0),'unresolved',len(bad))
    for r in bad[:3]:print('unresolved',*r)
    assert not bad and sum(F(1,2**len(r[0])) for r in cells)==1
    assert not covers(F(4),F(1),F(1)) and covers(F(399,100),F(1),F(1))
    assert not covers(F(401,100),F(1),F(1))
    p=Path('checks/chord_cells.tsv')
    table='binary_path\\tv_lower\\tv_upper\\tt_lower\\tt_upper\\ttail_to_tail_proof\\n'
    table=table.replace('\\t','\t').replace('\\n','\n')
    table+=''.join('\t'.join(map(str,r))+'\n' for r in cells)
    if '--write' in argv:
        if p.exists():assert p.read_text()==table
        else:p.write_text(table)
        print('PASS recorded chord partition',str(p),flush=True)
    elif p.exists():
        assert p.read_text()==table
        print('PASS matched chord partition',str(p),flush=True)
    print('PASS independent all-real chord proof, Gram >',delta,'I',flush=True)
if __name__=='__main__':main(sys.argv[1:])
