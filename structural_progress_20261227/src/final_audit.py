"""Read-only audit of the delivered tables, run receipts and proof data."""
from pathlib import Path
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json,re,sys,os,ast,csv
from datetime import datetime
if not __debug__:raise RuntimeError('run without -O')
def lines(p):return Path(p).read_text(encoding='utf-8').splitlines()
def read(p):return json.loads(Path(p).read_text())
def digest(p):return sha256(Path(p).read_bytes()).hexdigest()
def receipt(p,expected,marker):
    t=lines('logs/'+p+'.log')
    a=[v.split(' ',2)[2] for v in t if v.startswith('START ')]
    b=[v.split(' ',3)[3] for v in t if v.startswith('EXIT 0 ')]
    assert len(a)==expected and a==b,(p,len(a),len(b))
    assert not [v for v in t if v.startswith('EXIT ') and not v.startswith('EXIT 0 ')]
    assert t[-1].startswith(marker+' FINISHED') and not any('Traceback' in v for v in t)
    print('PASS',p,len(a),'exit 0',t[-1],flush=True)
def exact(p):
    a=[]
    for v in lines(p):
        if v.startswith('{"file"'):
            z=json.loads(v);z.pop('sec',None)
            assert Path(z['file']).is_file()
            a.append(z)
    return a
def audit_polar(full):
    p='logs/replay_sweep_strict.log';t=lines(p)
    a=[z for i in ('0','1','_lifts') for z in exact('logs/near'+i+'.jsonl')]
    b=exact(p);c=exact('logs/four_polar.jsonl');d=exact('logs/replay_extra_strict.log')
    assert len(a)==165 and len(c)==23 and len({q['file'] for q in a+c})==188
    assert all(q.get('certified')=='V+T,V-T < s I' for q in a)
    assert all(q['strict'] is True and q['independent'] is True for q in c)
    assert c==d
    assert a[:len(b)]==b,(len(b),next((i for i,(j,k) in enumerate(zip(a,b)) if j!=k),None))
    s=[ast.literal_eval(v.split(' sec ')[0]) for v in t if v.startswith("{'file':")]
    assert len(s)==4
    assert 'PASS integer Hermitian Schur reference cases 60' in t
    assert all(q in a for q in s),s
    if full:
        receipt('replay_sweep_strict',4,'EXTENDED sweep')
        assert a==b
        hdr=[' '.join(z.split()[:5]) for z in t if z.startswith('EXACT POLAR')]
        assert hdr==[f'EXACT POLAR {n} failed 0' for n in [82,81,2]],hdr
    print('PASS native/python and replayed records, ignoring elapsed time only:',len(b),'of 165 symmetric, 4 spot comparisons, 23 of 23 independent.',flush=True)
def audits(full):
    assert digest('originals/search_gen.c')=='97be212162e64c118f67d348e651fe98f3efecea65f6ae0ab7c3bcf177a4f7b0'
    assert digest('originals/search_perm_sym.c')=='d0ad037dca0362d3a4b19c198c8f1fa9f9ab71c208418397fb8a2490ccc6ac76'
    for name,hdr in [('base','BASE'),('deep','DEEP'),('joint','joint'),('dense','dense'),('compressed','COMPRESSED'),('cayley_0','CAYLEY 0'),('cayley_1','CAYLEY 1'),('path_R','RATIO 0'),('path_C','RATIO 1'),('exact_vectors','VECTORS')]:
        a=lines('logs/'+name+'.log')
        assert any(v.startswith(hdr+' FINISHED ') for v in a),name
        assert not any('Traceback' in v for v in a),name
    print('PASS original C hashes and 10 completion records.',flush=True)
    receipt('replay_strict',38,'REPLAY all')
    receipt('replay_saved',2,'EXTENDED saved')
    receipt('replay_extra_strict',10,'EXTENDED extra')
    receipt('replay_updated',8,'UPDATED')
    receipt('replay_affine_a',18,'AFFINE')
    receipt('replay_affine_b',16,'AFFINE')
    receipt('split_strict',3,'STRICT SPLIT')
    audit_polar(full)
    q=read('checks/search_stats.json');p=read('checks/polar_stats.json')
    assert q['full']['records']==205 and q['full']['unique']==p['physical']==201
    assert q['full']['maxN']==9216 and q['full']['maxRes']<4.66e-13 and q['full']['explicit']==23
    assert p['upper_strict']==187 and p['permutation']==14 and p['above_by_rounding']==75 and p['above_rounded_double']==41
    assert q['direct']['qr']==5280 and q['direct']['cayley']==22528 and q['direct']['tilt']==5632
    assert q['direct']['at_boundary']==12877 and q['path']['starts']==320 and q['path']['rows']==1856
    assert q['C_counts']=={'连续':216,'gen_0':129,'base_gen':372,'gen_1':1395,'置换':552,'带符号置换':552,'deep_gen':1152}
    print('PASS search counts and all summarized coverage counts.',flush=True)
    print('PASS full-space maxima',q['full'],flush=True)
    for a,b in [('exact_loc_hi93','51963918'),('exact_loc_lo32','51957185'),('exact_comm_g1','51901197'),('exact_comm_r07','51867270'),
                ('edge_radical_final','PASS'),('exact_edge','PASS'),('exact_curvature','PASS'),('exact_ratio','PASS'),('localizer_support','PASS')]:
        assert any(b in t for t in lines('logs/'+a+'.log')),a
    v=[l for l in lines('logs/exact_vectors.log') if l.startswith('PASS checks/')]
    assert len(v)==4
    for row,n in zip(v,[0,6,0,22]):assert 'rejected '+str(n)+' ' in row
    print('PASS selected proof, bound, vector and negative-control receipts.',flush=True)
    with Path('checks/physical_coverage.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    assert len(rows)==205
    assert all(digest(row['file'])==row['sha256'] for row in rows)
    counted=[r for r in rows if r['counted']=='1']
    assert len(counted)==len({r['file'] for r in counted})==201
    assert Counter(r['comparison_to_w2'] for r in counted)=={'strict':187,'non_strict':14}
    assert sum(int(r['W_gt_algebraic']) for r in counted)==75
    assert sum(int(r['W_gt_rounded']) for r in counted)==41
    for r in rows:
        for col in ('proof_record','physical_record'):
            rec=r[col]
            if rec=='STRUCTURE.md':
                assert col=='proof_record' and r['comparison_to_w2']=='non_strict'
                continue
            path,num=rec.rsplit('#',1)
            assert json.loads(lines(path)[int(num)-1])['file']==r['file']
    print('PASS 205 binary provenance rows and every linked verification and physical row.',flush=True)
    tags={'exact_physical_dual_wsl':['PASS: full unaveraged physical duals and four tamper tests'],
          'coverage_table':['PASS exact binary comparisons'],
          'completion_check_final':['PASS nonprojective compressed gates 80','PASS unrestricted completion 256'],
          'refined_constants':['PASS separated completion thresholds'],
          'refined_completion':['PASS generic 128','PASS skew 128'],
          'spin_transfer':['PASS generic samples 96','PASS balanced samples 96','PASS rank1 samples 96','PASS explicit auxiliary pairs 72'],
          'flag_transfer_final':['PASS mixed_blocks 72','PASS singletons 72','PASS three private flags'],
          'pair_extract':['PASS random 56 pairs 672','PASS cubic 56 pairs 672'],
          'axis_pinching':['PASS flagged 72','PASS unflagged 72','PASS contraction 72','PASS cubic 24','PASS penalty control'],
          'affine_table_replay':['PASS table 17 integer inputs, Bernstein PD 103907 tail corners 1088 audit calls 1224','PASS 17 digests'],
          'read_chords':['positive quadratics (47, 1, 337)','PASS 7 tamper tests','PASS determinant'],
          'cov_cover_final':['cover cells 21 unresolved 0','PASS full centered 2 by 2 Gram matrix strictly above 1/400'],
          'chord_final':['leaves 47 deepest 12 unresolved 0','PASS recorded chord partition'],
          'chord_replay':['PASS matched chord partition','PASS independent all-real chord proof, Gram > 1/400 I']}
    tags['axes_exact']=['PASS strict gap s-f in 10235140 10235141','PASS rejected three changes']
    tags['split_kernel_cmp']=['PASS common kernels of all nine forms','PASS equality at 3561/20000']
    tags['split_charpoly_midpoint']=['PASS independent characteristic coefficients checks/split_midpoint.json [40, 40, 14, 22, 18, 15, 22, 23, 22]']
    for name,n,c,bnd,freq in [('two',12847,256,52142350,[0,780000,1670000]),('three',12789,1024,52140491,[0,550000,1120000,1940000])]:
        path='checks/phase_'+name+'_refined.json'
        p=read(path)
        assert p['coef']==[1000000,0,0] and p['unit']==10**11
        assert Fraction(p['T'],p['unit'])+Fraction(8,500000)==Fraction(bnd,10**7)
        assert [e['freq'] for e in p['terms']]==freq
        tags['check_multiphase_'+name]=[digest(path)+'  '+path,f'Bernstein PD {n} tail corners {c}','ceil 1e-7 '+str(bnd),
                                   'PASS phase audit '+path+' gates 72','MULTIPHASE FINISHED']
        tags['multiphase_tamper_'+name]=['PASS seven negative controls for '+name,digest(path)]
    for z in ['1_6','89_500','3561_20000']:
        tag='k_'+z
        f='checks/split_'+tag+'.json'
        tags['exact_split_'+tag]=['PASS f + '+z.replace('_','/')+' m0 <= s at projective transmission','PASS five tamper checks']
        tags['split_audit_'+tag]=['PASS physical split '+f+' samples 120 positive m0 66']
        st='split_charpoly'+('_'+tag if z=='3561_20000' else '')
        tags.setdefault(st,[]).append('PASS independent characteristic coefficients '+f+' [40, 40, 14, 22, 18, 15, 22, 23, 22]')
    for k,need in tags.items():
        body=Path('logs/'+k+'.log').read_text()
        assert all(t in body for t in need) and 'Traceback' not in body,(k,need)
    print('PASS supplementary positive receipts',len(tags),'including two cubic-field proofs and both affine covers.',flush=True)
def resources():
    samples=[]
    for g in ['*.log','*.err']:
        for p in sorted(Path('logs').glob(g)):
            if p.name.startswith('final_audit') or p.name=='exact_physical_dual.log':continue
            for l in lines(p):
                if not l.startswith('guard '):continue
                f=re.match(r'guard (\S+) MemAvailable=(\d+)kB cpus=18-20 nice=\s*19 OMP=1 OpenBLAS=1 MKL=1 Rayon=1 cmd=',l)
                assert f,(p,l[:160])
                t=datetime.fromisoformat(f[1])
                assert t<datetime.fromisoformat('2026-12-27T07:30:00+08:00')
                samples.append((t,int(f[2])))
    assert len(samples)>300 and min(v for t,v in samples)>=12582912
    print('PASS guards in log files',len(samples),'min MemAvailable KiB',min(v for t,v in samples),'recorded interval',min(samples)[0].isoformat(),max(samples)[0].isoformat(),flush=True)
    print('All recorded guards: 18-20, nice=19, OMP/OpenBLAS/MKL/Rayon=1.',flush=True)
def links():
    docs=list(sorted(Path('.').glob('*.md')))+[Path('checks/search_tables.md')]
    bad=[];n=0
    for doc in docs:
        text=doc.read_text()
        for path in re.findall(r'\]\(([^)\n]+)\)',text):
            if path.startswith(('http://','https://','#')):continue
            q=path.split('#')[0]
            file=(doc.parent/q).resolve()
            n+=1
            if not file.is_relative_to(Path.cwd()) or not file.exists():bad.append((str(doc),path))
    if bad:print('UNRESOLVED',bad[:30],len(bad),flush=True)
    assert not bad
    m=Path('RESULT.md').read_text();a=Path('checks/search_tables.inc').read_text()
    assert m.count(a)==1
    assert a.replace('](','](../')==Path('checks/search_tables.md').read_text()
    assert Path('AFFINE.md').read_text().count(Path('checks/affine_table.inc').read_text())==1
    for record in lines('logs/reference_hashes.txt')+lines('logs/closing_hashes.txt'):
        if not re.match('^[a-f0-9]{64}  ',record):continue
        h,name=record.split('  ',1)
        assert digest(name)==h and m.count(record)==1,record
    print('PASS local links',n,'documents',len(docs),'all integrated search tables match the generated source once.',flush=True)
def main():
    full='--partial' not in sys.argv
    audits(full);resources()
    if '--docs' in sys.argv:links()
    print('AUDIT FINISHED',('full' if full else 'partial'),flush=True)
if __name__=='__main__':main()

