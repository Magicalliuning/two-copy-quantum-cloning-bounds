"""Consolidate only the slot's own saved trial records and physical replays."""
from pathlib import Path
import json,math,re,sys
from collections import Counter,defaultdict
from decimal import Decimal,getcontext
getcontext().prec=48
s=Decimal('5.197042499290087486234295')
w=(s+4)/16
S=float(s);W=float(w)
def read(p):
    return [json.loads(x) for x in Path(p).read_text().splitlines() if x.strip()]
def diff(a,b=s):
    v=Decimal.from_float(float(a))-b
    return format(v,'+.2E').lower()
def fmt(a):return format(a,'.15f')
def fmtw(a):return format(a,'.15f')
def sci(a):return format(a,'.2e')
def table(h,rows):
    assert all(len(a)==len(h) for a in rows)
    return '\n'.join('| '+' | '.join(map(str,t))+' |' for t in [h,['---']+['---:']*(len(h)-1),*rows])
def artifact(p):return '['+p.stem.split('_')[-1]+']('+str(p)+')'
def checks():
    names='initial deep sym random joint dense compressed cayley_R cayley_C path_R path_C'.split()
    count=[13,22,20,6,22,22,12,36,36,8,8]
    D={};collect=[]
    for k,num in zip(names,count):
        p='logs/full_'+k+'.jsonl';a=read(p);assert len(a)==num,(p,num,len(a))
        for z in a:
            f=z['file']
            assert Path(f).is_file(),f
            assert 256<=z['N']<=9216 and z['res']<5.e-9
            assert max(abs(z[b]) for b in ('df','bal','unit','Perr'))<2.e-9
            assert z['W']+1.e-9>=z['Wcol'] and z['W']<=W+1.e-10
            if '_gen_' in f:assert z['full_diff']<1.e-9 and z['Mv_error']<1.e-9
            if f in D:
                assert 'base_cont' in f and k=='sym'
                assert abs(D[f]['W']-z['W'])<1e-10
            D[f]=z
        collect.append([f'[{k}]({p})',num,max(z['N'] for z in a),
                        sci(max(z['res'] for z in a)),sci(max(abs(z['df']) for z in a)),
                        sci(max(abs(z['bal']) for z in a)),diff(max(z['W'] for z in a),w)])
    assert len(D)==201
    assert not list(Path('data').glob('*candidate*')) and not list(Path('data').glob('*_hit*.npz'))
    return D,collect
def data_group(key,count):
    d={}
    for p in sorted(Path('data').glob(key+'_*.jsonl')):
        a=read(p)
        if key=='cayley' and a[0]['seed']<281000:continue
        ic=a[0]['ic'];m=a[0]['k' if key=='compress' else 'm']
        t=(m,ic);assert t not in d
        nt=len(set(z['t'] for z in a))
        expected=(32 if m in (8,12) else 16) if key=='path' else count
        assert nt==expected and set(z['t'] for z in a)==set(range(nt)),p
        assert all(z['ic']==ic and z['seed']==int(p.stem.split('_')[-1]) and z['f']<=S+1.e-10 for z in a)
        assert len(a)==nt or (key=='path' and sum(z['phase']=='release' for z in a)==nt)
        if key=='cayley':
            assert sum('tilt_f' in z for z in a)==nt//4
            assert all(z['Wcol']<=W+2.e-14 and z['f']<=S+2.e-13 and z.get('tilt_f',0)<=S+2.e-13 for z in a)
        b=D[str(p.with_suffix('.npz'))]
        if key!='path':assert abs(b['f']-max(z['f'] for z in a))<1.e-11,p
        d[t]=(a,b,p)
    return d
def flat(d):return [z for rows,b,p in d.values() for z in rows]
def titles(m,ic):return ('复' if ic else '实')+str(m)
def filescore(d):return max(z['W'] for a,z,p in d.values())
def phase(a):
    for z in a:
        yield z['f'],z['m0'],'终'
        if 'tilt_f' in z:yield z['tilt_f'],z['tilt_m0'],'偏'
def section(h,note,headers,rows,end=''):
    doc.append('### '+h+'\n\n'+note+'\n\n'+table(headers,rows)+(('\n\n'+end) if end else ''))
D,collect=checks()
doc=[];summary={}
general=[];others=[];cls=Counter()
for p in sorted(Path('data').glob('*.txt')):
    line=p.open().readline().split()
    raw=line[-1];tr,it,sd=map(int,line[-4:-1])
    z=D[str(p)];n=z['N']
    if '_gen_' in p.name:
        a,b,ic=map(int,line[:3]);assert n==64*a*b
        mode=('复' if ic else '实')+f' ({a},{b})'
        typ='加深' if 'deep' in p.name else '首轮'
        cls['gen_'+str(ic)]+=tr;cls[p.stem.split('_')[0]+'_gen']+=tr
        assert z['full_diff']<=1.e-10
        general.append([mode,typ,artifact(p),f'{tr}×{it}',n,raw,fmt(z['f']),fmtw(z['W']),sci(z['res'])])
    else:
        mode,m,neg,sgn=map(int,line[:4]);assert n==16*m*m and neg==0
        lbl=['连续','置换','带符号置换'][mode+sgn];cls[lbl]+=tr
        others.append([mode+sgn,m,artifact(p),f'{tr}×{it}',n,raw,fmt(z['f']),diff(z['f']),fmtw(z['W']),sci(z['res'])])
assert len(general)==17 and len(others)==20
summary['C_counts']=dict(cls)
section('四门搜索 search_gen',
        f"首轮 {cls['base_gen']} 次，加深 {cls['deep_gen']} 次。按门类型合计，实数 {cls['gen_0']} 次、复数 {cls['gen_1']} 次。种子链接指向原始数值文件。每一行都另外构造了完整稠密物理矩阵做 Hermitian 特征值核对。",
        ['门与私有维数','批次','种子','重启×步数上限','N','C 的 f','物理重算 f','真实 W','残差'],general)
kinds=['连续','置换','带符号置换']
others.sort(key=lambda row:row[:2])
for t in others:t[0]=kinds[t[0]]
section('对称连续与退火搜索 search_perm_sym',
        f"连续实正交 {cls['连续']} 次，普通置换与带符号置换各 {cls['置换']} 次。全部取无符号物理交换。退火文件只保存置换与列符号，复算时先在复对称矩阵空间重新求最大本征向量。连续分支直接使用保存的态。Δf 指物理重算值减 s。",
        ['门','m','种子','重启×步数上限','N','C 的 f','物理重算 f','Δf','真实 W','残差'],others)
Q=data_group('joint',40);F=data_group('dense',200);C=data_group('cayley',1024)
assert len(Q)==len(F)==len(C)==22
modes=[(m,ic) for m in range(4,25,2) for ic in (0,1)]
batch=[];P=[]
for t in modes:
    m,ic=t;title=titles(*t);a,b,p=C[t]
    q1,b1,p1=Q[t];q2,b2,p2=F[t]
    qmax=max(z['f'] for z in q1+q2)
    count=sum(abs(z['f']-S)<1e-9 for z in a)
    final=[z for z in a if z['m0']>=.01]
    peak=max(final,key=lambda z:z['f'])
    vals=list(phase(a))
    ratio,mode=min(((S-f)/u,tag) for f,u,tag in vals if u>1e-4)
    pos,kind=max((f,tag) for f,u,tag in vals if u>=.01)
    pr=p.with_name(p.stem+'_ratio.npz');pp=p.with_name(p.stem+'_positive.npz')
    assert abs(D[str(pp)]['f']-pos)<1e-10
    assert abs(D[str(pr)]['f']-min(((S-f)/u,f) for f,u,tag in vals if u>1e-4)[1])<1e-10
    batch.append([title,artifact(p1)+' / '+artifact(p2),diff(qmax),artifact(p),count,fmt(b['f']),diff(b['f']),fmtw(b['W']),sci(b['res'])])
    P.append([title,len(final),format(peak['f'],'.12f'),format(peak['m0'],'.8f'),f'[{pos:.12f}]({pp}) {kind}',f'[{ratio:.9f}]({pr}) {mode}',fmtw(D[str(pr)]['W'])])
cand=flat(C);both=flat(Q)+flat(F)
v0=[a for a in cand if a['m0']>=.01];best=max(v0,key=lambda a:a['f'])
summary['direct']=dict(qr=len(both),cayley=len(cand),tilt=sum('tilt_f' in z for z in cand),positive=len(v0),positive_best=best,qr_peak=max(z['f'] for z in both),peak=max(z['f'] for z in cand),peakWcol=max(z['Wcol'] for z in cand),score_err=max(abs(z['raw']-z['f']) for z in cand),at_boundary=sum(abs(z['f']-S)<1.e-9 for z in cand),largest_m0_at_boundary=max(z['m0'] for z in cand if abs(z['f']-S)<1e-9))
section('直接优化混合目标的 22 个实复组合',
        "每行有两组 QR 搜索，各 40 次和 200 次，迭代上限依次为 220 和 280。第三组 Cayley 搜索每行 1,024 次，末段直接最大化 f，最多 240 步。其中 256 次先走 120 步带偏置的预优化。近界数统计末段重算 f 与 s 相差不足 1e−9 的次数。ΔQR 使用两轮 QR 的最好值，其余分数及残差来自每行 Cayley 的优胜门。实与复后面的数字是 m。",
        ['门','QR 种子','ΔQR','Cayley 种子','近界数','f','Δf','真实 W','残差'],batch,
        f"22,528 次 Cayley 主搜索中共有 {summary['direct']['at_boundary']:,} 次落在上述近界带里，这些态的 m₀ 最大为 {summary['direct']['largest_m0_at_boundary']:.4g}。原始内核与重新正交化后物理重算 f 的最大差为 {summary['direct']['score_err']:.3g}。另有先导实 m=4、复 m=10 各 64 次，末段上限 180 步，见 [先导日志](logs/cayley_pilot.log)。先导未并入主表。")
section('保持正 m₀ 的样本',
        "前三个数值列限末段直接优化且 m₀≥0.01 的记录。后两列把偏置阶段的保存点也纳入，标记“终”表示末段，“偏”表示偏置阶段。最大 f 仍限 m₀≥0.01，最小比值 ρ=(s−f)/m₀ 使用 m₀>0.0001。最右列是该比值样本的物理最高得分。阈值仅用于筛选样本。",
        ['门','末段数','末段最高 f','对应 m₀','两阶段最高 f','两阶段最小 ρ','比值门 W'],P,
        f"末段共 {len(v0):,} 条 m₀≥0.01，最高 f 为 {best['f']:.15f}。初始偏置用于寻找难例，不用偏置目标的数值与 s 比较。")
K=data_group('compress',140);assert len(K)==10
section('直接从压缩矩阵和低秩等距门起步',
        '每行 140 次，m=4k。k 是优化时的态支撑维数上限，零奇异值可以使最终秩更小。另有两个旧样本的无符号提升对照，详见 [提升界](SIGNED_LIFT.md)。',
        ['门与 k','m','种子','f','Δf','真实 W','残差'],[[titles(*t),4*t[0],artifact(p),fmt(b['f']),diff(b['f']),fmtw(b['W']),sci(b['res'])] for t,(a,b,p) in sorted(K.items())])
H=data_group('path',16);assert len(H)==16
rows=[]
for t,(a,b,p) in sorted(H.items()):
    j=min((z for z in a if z['ratio'] is not None),key=lambda z:z['ratio'])
    assert abs(b['f']-j['f'])<2e-10
    rows.append([titles(*t),artifact(p),len(set(z['t'] for z in a)),len(a),f"{j['ratio']:.11f}",f"{j['m0']:.9f}",f"{j['f']:.12f}",fmtw(b['W']),sci(b['res'])])
summary['path']=dict(starts=sum(len(set(z['t'] for z in a)) for a,b,p in H.values()),rows=len(flat(H)),best_ratio=min(z['ratio'] for z in flat(H) if z['ratio'] is not None),highest_f=max(z['f'] for z in flat(H)))
section('追加的比例优化与释放',
        "按 8 个 m 分别做实复延续。从正 m₀ 目标出发，按当前比值调整 f+λm₀ 的 λ，最后释放回原目标。最小比值在整条路径中选，要求 m₀>1e−6。最大 f 和最小比值通常出现在不同的步骤。各行保存并核对比值最小点。",
        ['门','种子','路径数','保存点','最小 ρ','对应 m₀','对应 f','真实 W','残差'],rows,
        f"合计 {summary['path']['starts']} 条路径，{summary['path']['rows']:,} 次末端或中间点物理得分核对。实 m=8 的额外有理化结果见 [精确样本](RATIO_WITNESS.md)。")
summary['full']=dict(unique=len(D),records=sum(int(z[1]) for z in collect),maxN=max(z['N'] for z in D.values()),maxRes=max(z['res'] for z in D.values()),maxW=max(z['W'] for z in D.values()),maxDiff=max(z.get('full_diff',0.) for z in D.values()),maxProduct=max(z.get('Mv_error',0.) for z in D.values()),maxBalance=max(abs(z['bal']) for z in D.values()),explicit=sum('full_dense' in z for z in D.values()))
section('全物理空间核对记录',
        '残差为 ‖My−Wy‖₂。Δ输入比较 Bell 列重算的 f 与传入值，退火分支的传入值是重求态后的本征值。平衡误差来自含两个端点亏量的恒等式。ΔW 取组内最高 W 减 w₂。',
        ['日志','条目','最大 N','最大残差','最大 Δ输入 绝对值','最大平衡误差','ΔW'],collect,
        f"共 {summary['full']['records']} 条，按文件去掉 initial 和 sym 重叠的 4 个连续门后是 {len(D)} 个样本。含 6 个随机四门、14 个解析直和样本和 2 个无符号提升样本。显式重建完整稠密矩阵的 {summary['full']['explicit']} 例中，矩阵向量积最大误差 {summary['full']['maxProduct']:.3g}，最高本征值最大差 {summary['full']['maxDiff']:.3g}。另行核验的有理门与有符号正对照未计入此表。")
info='\n\n'.join(doc)+'\n'
Path('checks/search_tables.inc').write_text(info)
Path('checks/search_tables.md').write_text(info.replace('](','](../'))
Path('checks/search_stats.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(summary,ensure_ascii=False),flush=True)
print('PASS all search tables and record counts',flush=True)

