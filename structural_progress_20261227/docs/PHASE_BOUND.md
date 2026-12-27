# 任意复门的连续谱相位不等式

**最终无条件界为 \(f\le5.2140491\)**，见第 5 节。以下先给出单个非零频率的完整证明与核验方法。

无私有符号翻转，\(S=S_0\otimes I\)。对任意有限维、任意复等距门以及复对称归一化态，有
\[
 \boxed{\displaystyle f=r+4\gamma v\le
            \frac{26074571}{5000000}=5.2149142 .}                   \tag{1}
\]
这是去掉端点亏量后对单门目标的界，仍高于 \(s\)。它收紧了 [输出投影界](OUTPUT_PROJECTION.md)，不改变两拷贝博弈的已知上下界。在 [控制定理](CONTROL_THEOREM.md) 所覆盖的门上仍应使用更强的 \(s\)。

## 1. 对每个谱比保留相位

沿用 [物理坐标](PHYSICAL_DUAL.md) 的 \(p,b,V_{ij},L_{ij},F,\mathcal R\)，以及 [输出投影](OUTPUT_PROJECTION.md) 的无权矩阵 \(E_{ab}=C_a^*C_b\)。这里 \(C_{tu}=(-1)^t A_{u,1-t}\)，每个标号 \(a=(t,u)\) 有 8 个值。取正 Takagi 谱 \(x\)，\(\sum_jx_j^2=1\)。对任意两列 \(j,l\)，令
\[
 y_{jl}^+=\operatorname{Re}[(E_{ab})_{jl}]_{ab},\qquad
 y_{jl}^-=\operatorname{Im}[(E_{ab})_{jl}]_{ab},\qquad
 M_{jl}^\sigma=y_{jl}^\sigma(y_{jl}^\sigma)^T,\qquad
 \theta_{jl}=\log(x_l/x_j).
\]
其中 \(M^\sigma_{lj}=F M^\sigma_{jl} F\)。定义
\[
 U_\sigma(\nu)=\sum_{jl}x_jx_l e^{i\nu\theta_{jl}} M^\sigma_{jl},\qquad
 H_\nu=U_+(\nu)+U_-(\nu),\quad Q_\nu=U_+(\nu)-U_-(\nu).
\]
于是 \(H_0=H,Q_0=Q\)。对每个实数 \(\nu\) 都有
\[
        \mathcal R(H_\nu)\succeq0,\qquad \mathcal R(Q_\nu)\succeq0.    \tag{2}
\]
确实，取 \(z_j=x_j e^{-i\nu\log x_j}\)。分别作
\(G_{ac}=C_a\operatorname{diag}(z) C_c^*\) 和
\(G_{ac}=C_a\operatorname{diag}(z) C_c^T\)。
将 \(\operatorname{Tr}G_{bd}^*G_{ac}\) 排成 \(ac,bd\) 元，再和只共轭各 \(C_a\)、保持 \(z\) 不变的矩阵平均，按元素展开即得 (2)。两者都是 Gram 矩阵的转置，因而为厄米正半定。特别要保留 \(z_j\bar z_l\) 的次序。

对角列的实部向量在 \(\{F=+I\}\) 内，与 \(L_{01},L_{10},L_{00}-L_{11}\) 正交。对角列的虚部向量在 \(\{F=-I\}\) 内，与四个 \(L_{ij}\) 均正交。对 \(j\ne l\)，两种符号均与所有 \(L_{ij}\) 正交。这些条件只用等距性。三个实空间的维数依次是 \(34,27,60\)。

## 2. 可检验的乘子条件

下述一般式可以同时处理 \(af+c v+d m_0\)，其中 \(a>0\)。取 \(g=953052060034318/10^{15}>\gamma\)，设
\[
 \begin{aligned}
 C'&=\tfrac12(ag+(c+2d)/4)(pb^T+bp^T),\\
 D'&=a\sum_{ij}V_{ij}V_{ji}^T-d\,bb^T/8 .
 \end{aligned}
\]
因 \(4v=p^THb,\ m_0=2v-b^TQb/8\)，
\(\langle C',H\rangle+\langle D',Q\rangle=a(r+4g v)+cv+d m_0\)。
取 32 阶正矩阵 \(L\)，令 \(Y=I_2\otimes L,\ \ell=\operatorname{vec}(\operatorname{Tr}_4 L)\)。对有限个非负频率，给定 64 阶厄米正矩阵 \(P_\nu,Q'_\nu\)。记 \(\operatorname{sym} A=(A+A^T)/2\)，定义
\[
 \begin{aligned}
 B_{\nu,\sigma}&=\mathcal R(P_\nu+\sigma Q'_\nu),\\
 K_\sigma(\theta)&=Tpp^T-C'-\sigma D'-\operatorname{sym}(p\ell^T)+\epsilon I\\
 &\quad+(e^\theta Y+e^{-\theta}FYF)/2\\
 &\quad-\sum_\nu\operatorname{sym}\big(
           \cos(\nu\theta)\operatorname{Re} B_{\nu,\sigma}
             +\sin(\nu\theta)\operatorname{Im} B_{\nu,\sigma}\big).
 \end{aligned}                                                       \tag{3}
\]
只需证明 \(K_\sigma(0)\) 在相应对角列空间上正半定，及 \(K_\sigma(\theta)\) 在 60 维空间上对所有实 \(\theta\) 正半定。此时
\[
 \begin{aligned}
 T+\epsilon\operatorname{Tr}H-a(r+4gv)-cv-dm_0
 =&\ \langle L,I_4\otimes\rho-\operatorname{Tr}_t B\rangle\\
 &+\sum_\nu\big(\langle P_\nu,\mathcal R(H_\nu)\rangle+
             \langle Q'_\nu,\mathcal R(Q_\nu)\rangle\big)\\
 &+\sum_{\sigma,j,l}x_j x_l\langle K_\sigma(\theta_{jl}),M^\sigma_{jl}\rangle
 \ \ge 0 .                                                        \tag{4}
 \end{aligned}
\]
第一行使用 [输出投影式 (1)](OUTPUT_PROJECTION.md)，其中 \(B=\sum_{\sigma jl}x_l^2 M_{jl}^\sigma\)，\(\rho\) 由 \(p^TH\) 改排。最后一行的两个指数项交换 \(j,l\) 后给出同一总和。三角项用 \(\operatorname{ReTr} X^*Y\) 的实、虚部分别配对，故 (4) 为恒等式。由 \(\operatorname{Tr}H\le8\) 得
\[
                  af+cv+dm_0\le T+8\epsilon .                        \tag{5}
\]

## 3. 整数与有理数复验

[本式的矩阵](checks/phase_final.json) 存全部原始坐标，矩阵及 \(T\) 的分母是 \(10^{11}\)，频率、\(a,c,d\) 的分母是 \(10^6\)。本例 \(a=1,c=d=0,\nu\in\{0,1\}\)，\(T=5.2149022,\epsilon=3/2000000\)。[检查器](src/exact_phase.py) 使用 Python 标准库，无浮点数，无外部求解器。独立复验命令如下，须在笔记本工作副本上执行。

~~~sh
./guard.sh python3 src/exact_phase.py checks/phase_final.json 3/2000000
./guard.sh python3 src/phase_tamper.py
./guard.sh python3 src/phase_audit.py checks/phase_final.json 3/2000000
~~~

### 3.1 有限矩阵

乘子逐一验证实化后正定。整数 Schur 消元的每一步在正主元 \(h\) 上，从剩余子矩阵的各元素减去 \(\lfloor b_i b_j/h\rfloor\)，另在对角线上减去当前阶数。相对精确 Schur 补，每个外积项的舍入差绝对值小于 1，故由行和估计，新矩阵在半正定序下不大于精确 Schur 补。直至最后一个正主元，足以证明原矩阵正定。

对式 (3) 的每个系数矩阵都核验交换 \(F\) 的偶奇性，故 \(K_\sigma(-\theta)=FK_\sigma(\theta)F\)。另外逐元素验证其保持 \(|\#1(a)-\#1(b)|\) 的分块，并与带符号全位翻转 \(e_i\mapsto(-1)^{\#1(i)}e_{63-i}\) 交换。检查器在每一分块中用有理消元求约束的核，检查所得基间正交、总秩和与完整约束的正交性。两个 60 维空间各自分为 \(9,9,14,14,6,6,1,1\)。此分解是乘子自身经核验的性质，对实际门没有旋转对称要求。

### 3.2 整个实半轴

在整数中心 \(j\) 置 \(\theta=j\pm u/2,\ 0\le u\le1\)。于 \(1,\nu\) 先用次数 95 的 Taylor 公式和余项包住 \(e,\cos\nu,\sin\nu\)，通过加法公式得到整数中心的区间。中心和所有后续系数均用分母 \(10^{50}\) 的有向取整算术。对 \(u\) 展开至 28 次，每项系数区间宽度检查不超过 \(10^{-28}\)。指数频率是 1，角频率不超过 2。由 \(|u|\le1\)，每个指数项的尾界可取 \(3e^{\pm j}/29!\)，正弦余弦尾界可取 \(3/29!\)。按子块系数绝对值加权，乘以块阶数得到算子范数的误差界。程序逐个中心断言连同舍入误差后小于 \(10^{-11}\)，在计算多项式的对角线上多减去此值。

将各多项式的幂系数 \(A_r\) 按
\(\sum_{r=0}^i\binom{i}{r} A_r/\binom{28}{r}\)
转成 Bernstein 系数，对每个矩阵验证正定。必要时使用中点细分，全部用整数运算。对于尾部 \(\theta\ge q\)，去掉非负的逆向指数项，以 \((27/10)^q\) 代替 \(e^\theta\)，在全部正余弦坐标的立方体角点检查正定。这样对任意大谱比也成立。

[完整日志](logs/exact_phase_final.log) 记录 156 个初始半区间，细分深度至多 5，共 10,556 个正定系数矩阵，另有 64 个尾部角点。所有尾部从 \(q=4,5,6\) 之一开始。[篡改测试](logs/phase_tamper.log) 分别拒绝压低常数、负乘子、破坏厄米性、越界频率和改分母。

### 3.3 物理公式的独立数值核对

[独立收缩程序](src/phase_audit.py) 用实际等距门直接构造四个乘积 Gram 矩阵和投影余项，再将式 (3) 的原坐标系数逐列收缩。[72 个测试](logs/phase_audit.log) 包含实复门、平坦谱、大跨度谱、四种三维块重数及其共同基旋转。式 (4) 的最大差为 \(9.96\cdot10^{-15}\) 以内，Gram 差在 \(7.94\cdot10^{-16}\) 以内。抽检用于发现指标错误，证明本身依靠第 1 至 3.2 节的恒等式和整数检验。



## 4. 达到边界时更窄的必要区间

以下三张表分别重复 (2) 到 (5) 的完整证明，只有线性目标和乘子不同。最后一列给出完整区间检验的正定 Bernstein 系数总数。每个证书另有 64 个无穷尾部角点和 72 个独立样本的物理核对。

| 线性目标 | \(T\) | \(\epsilon\) | 有理上界 | 证明与数值核对 |
|---|---:|---:|---:|---|
| [\(3f/2+m_0\)](checks/phase_mhi.json) | 7.9716126 | 0.000003 | 7.9716366 | [8,961](logs/exact_phase_mhi.log) · [核对](logs/audit_phase_mhi.log) |
| [\(f/2+v\)](checks/phase_vhi.json) | 3.5493647 | 0.000003 | 3.5493887 | [9,251](logs/exact_phase_vhi.log) · [核对](logs/audit_phase_vhi.log) |
| [\(4f/5-v\)](checks/phase_vlo.json) | 3.2708515 | 0.0000015 | 3.2708635 | [8,642](logs/exact_phase_vlo.log) · [核对](logs/audit_phase_vlo.log) |

若 \(f\ge s\)，立刻有
\[
  \frac45s-3.2708635\le v\le3.5493887-\frac12 s,\qquad
                    m_0\le7.9716366-\frac32s .
\]
由 \(r=f-4\gamma v\)，将两条 \(v\) 界中的 \(s\) 换回 \(f\) 消去 \(v\)。所得上界随 \(f\) 递减，下界随 \(f\) 递增。故 [有理交集核验](src/phase_support.py) 给出下列向外取整的必要区间，详见 [日志](logs/phase_support.log)。
\[
 \boxed{0.88677<v<0.95087,\qquad
       1.57213<r<1.81649,\qquad 0\le m_0<0.17608.}
\]
若为严格违例，还必须 \(m_0>0\)，由 [零单失败定理](DENSE_EQUALITY.md) 保证。

## 5. 加入更多频率后的无条件界

仍使用第 1 到第 3 节的同一物理恒等式、同一误差控制和 \(a=1,c=d=0\)。分别选择两个和三个非零频率，每组另外包含 0。取 \(\epsilon=1/500000\)。两组都在完整实轴上验证。
\[
 \boxed{\displaystyle f\le 5.2140491\qquad
    \text{任意有限维实门、复门及复对称归一化态}.}
\]
这只给出无符号单门混合目标的上界。它仍高于 \(s\)，不能用于缩小本文采用的博弈值区间。

| 非零频率 | \(T\) | \(T+8\epsilon\) | 初始半区间 | Bernstein 正定矩阵 | 尾部角点 | 72 例最大残差 |
|---|---:|---:|---:|---:|---:|---:|
| [0.78、1.67](checks/phase_two_refined.json) | 5.2142190 | 5.2142350 | 204 | [12,847](logs/check_multiphase_two.log) | 256 | \(<9.74\cdot10^{-15}\) |
| [0.55、1.12、1.94](checks/phase_three_refined.json) | 5.2140331 | 5.2140491 | 222 | [12,789](logs/check_multiphase_three.log) | 1,024 | \(<9.95\cdot10^{-15}\) |

各组细分深度至多 5。每个非零频率有余弦、正弦两个坐标，故每个尾部需要 \(4^j\) 个角点，其中 \(j\) 为非零频率个数。两个符号共 16 个分块。频率均不大于 2，第 3.2 节所用的区间 Taylor 余项仍适用。[负对照程序](src/multiphase_tamper.py)分别拒绝压低目标、末项乘子出现负对角元、虚部对角元不为零、最后一个频率越界、错误缩放、JSON 重键及浮点目标，见[双频](logs/multiphase_tamper_two.log)和[三频](logs/multiphase_tamper_three.log)记录。

最初[网格试探程序](src/multiphase.py)计算了待补网格，但没有把它赋给下一轮。最初两份日志中的网格始终为 17 个点，见[双频诊断](logs/multiphase_two.log)、[三频诊断](logs/multiphase_three.log)。相应的未修正输出不用于上界。后续[修正程序](src/multiphase_refine.py)复用第一轮的种子并断言网格严格增长，实际序列分别是 [39、52、59、62](logs/multiphase_two_refined.log) 和 [39、54、63、68](logs/multiphase_three_refined.log)。数值求解状态和有限网格不提供证明。两组最终数据均以导出的整数乘子重新开始验算。

~~~sh
bash src/check_multiphase.sh two 1/500000
bash src/check_multiphase.sh three 1/500000
./guard.sh python3 src/multiphase_tamper.py two 1/500000
./guard.sh python3 src/multiphase_tamper.py three 1/500000
~~~
