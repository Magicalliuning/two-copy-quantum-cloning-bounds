"""Bind the 17 integer inputs to the human-readable table and two reruns."""
from affine_chords import data,plane
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import re,sys
if not __debug__:raise RuntimeError('run without -O')
tags='gup lowmix ev92 p15 p40 p70 n12 n12l n12h n24 n24l n24h n40 n40l n40h n60 n80'.split()
def decimal(f):
    a=f*10**7
    assert a.denominator==1 and a>0
    return str(int(a)//10**7)+'.'+str(int(a)%10**7).zfill(7)
def main():
    verify='--replay' in sys.argv
    replay=''
    if verify:
        for tag in ['a','b']:
            r=Path('logs/replay_affine_'+tag+'.log').read_text()
            assert 'Traceback' not in r and r.splitlines()[-1].startswith('AFFINE FINISHED ')
            replay+=r
    table=['| 数据 | '+r'\(a\) | \(b\) | \(q\) | \(\epsilon\) | \(B=T+8\epsilon\) | Bernstein 正定矩阵 | 原坐标检验 |',
           '|---|---:|---:|---:|---:|---:|---:|---:|']
    total=0;resid=F(0)
    for tag in tags:
        e=F(1,10000 if tag=='p40' else (100000 if tag in ['ev92','lowmix'] else 40000))
        B,v,r,y,h,j=data(tag)
        if tag in ['gup','lowmix']:
            assert (v,r,y,h,j)==({'gup':(0,-270000,300000,0,0),'lowmix':(-400000,-100000,0,0,0)}[tag])
            a=b=q='—'
        else:
            b,a,d,name=plane(tag)
            q=F(-j,10**6)
        file=Path('checks/moment_'+tag+'.json')
        path=Path('logs/exact_moment_'+tag+('_retry' if tag=='p40' else '')+'.log')
        audit=Path('logs/audit_moment_'+tag+'.log')
        exact=path.read_text().splitlines()
        physical=audit.read_text().splitlines()
        assert ' '+str(e)==exact[1][-len(str(e))-1:] and str(e) in physical[0]
        assert 'PASS phase audit '+str(file)+' gates 72 residual ' in physical[-1]
        assert 'Traceback' not in exact and 'Traceback' not in physical
        n=int(re.search(r'Bernstein PD (\d+) tail corners 64',exact[-2])[1]);total+=n
        resid=max(resid,F(physical[-1].split(' residual ')[1].split()[0]))
        if verify:
            digest=sha256(file.read_bytes()).hexdigest()
            assert replay.count(digest+'  '+str(file)+'\n')==1
            assert replay.count('\n'.join(exact[1:])+'\n')==1,tag
            assert replay.count(physical[-1]+'\n')==1,tag
        table.append(f'| [{tag}]({file}) | {a} | {b} | {q} | {e} | {decimal(B)} | [{n:,}]({path}) | [72 例]({audit}) |')
    table='\n'.join(table)+'\n'
    f=Path('checks/affine_table.inc')
    if '--write' in sys.argv and not f.exists():f.write_text(table)
    assert f.read_text()==table
    if '--docs' in sys.argv:assert Path('AFFINE.md').read_text().count(table)==1
    print('PASS table',len(tags),'integer inputs, Bernstein PD',total,'tail corners',64*len(tags),'audit calls',72*len(tags),'max residual',resid)
    if verify:print('PASS 17 digests, 17 exact replays and 17 matching physical audits')
if __name__=='__main__':main()
