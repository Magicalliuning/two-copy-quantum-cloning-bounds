# 传输与偏迹的联合方差下界

在 \(S=S_0\otimes I\) 下，取任意有限维、任意实或复等距门。在正 Takagi 支撑上写 \(X=x>0,\ \operatorname{Tr}x^2=1\)。记
\[
 E=K^*K,\quad G=\operatorname{Tr}_{\rm test}(A^*\Pi_-A),\qquad
 (M,N)_x=\operatorname{Tr}(MxNx),\quad \mu(M)=\operatorname{Tr}(Mx^2).
\]
这是厄米矩阵实向量空间上的内积。\((M,M)_x=\|\sqrt x M\sqrt x\|_F^2\)。令
\[
 v=\mu(E),\quad t=\mu(G),\quad w=(E,E)_x,\quad y=(G,G)_x,\quad z=(E,G)_x,
 \qquad \Gamma=\begin{pmatrix} w-v^2&z-vt\\z-vt&y-t^2\end{pmatrix}.
\]
记 \(\nu_E=w-v^2,\ \nu_G=y-t^2,\ c=z-vt\)。矩阵乘积中的第二个厄米矩阵没有取共轭。活动支撑外的列不参与这些定义。

**定理。** 对任意达到或超过比较基准的态，包含未优化的态，
\[
 \boxed{\quad f\ge s\quad\Longrightarrow\quad
     \Gamma\succ \tfrac1{400} I_2,\qquad
     v+\tfrac14 t>\frac{37696619929}{40000000000}.\quad}              \tag{1}
\]
例如对每一对实数 \(a,b\) 同时有
\[
 \|\sqrt{x}(E-aI-bG)\sqrt{x}\|_F^2>
         (v-a-bt)^2+\frac{1+b^2}{400}.
\]
因此即使允许自由截距和任意斜率，\(E\) 与 \(G\) 也不能太接近仿射关系。第 5 节给出不显含 \(x\) 的结论。特别地，在复活动支撑上能选两个正交单位向量，使 \(G\) 的期望完全相同，而 \(E\) 的期望相差超过 \(0.1\)。也可以互换二者，或将二者作任意平面旋转。

## 1. 由物理正定条件得到的支撑面

沿用[连续谱相位证明](PHASE_BOUND.md)中 \(H,p,b_{\rm phys}\) 的记号。设 \(u=p-(V_{00}+V_{11})/2,\ d=b_{\rm phys}/4\)，两者分别收缩成 \(G,E\)。因此 \(t=p^THu,\ v=p^THd,\ y=u^THu,\ z=d^THu,\ w=d^THd\)。在该证明式 (3) 的 \(C'\) 中加入相应的实对称外积，即可给目标加上上述量的任意实线性组合。各组均验证相位证明式 (4) 右侧的正定性，包括任意正谱比及其无穷端。

下表的 gup、lowmix 两行依次表示
\[
  f-0.27t+0.30y\le 5.2246565,\qquad
  f-0.4v-0.1t\le 4.8200763.                                         \tag{2}
\]
其余每行表示
\[
        f+2qa v-2qab t-qb^2 y+2qb z-qw\le B.                        \tag{3}
\]
这里 \(q>0\) 仅为本表的标量系数。整数文件中 coef 和 more 按各自的顺序存储
\((1,2qa,0)\)、\((-2qab,-qb^2,2qb,-q)\)，缩放因子为 \(10^6\)。右侧 \(B\) 已包括 \(8\epsilon\)。

| 数据 | \(a\) | \(b\) | \(q\) | \(\epsilon\) | \(B=T+8\epsilon\) | Bernstein 正定矩阵 | 原坐标检验 |
|---|---:|---:|---:|---:|---:|---:|---:|
| [gup](checks/moment_gup.json) | — | — | — | 1/40000 | 5.2246565 | [5,771](logs/exact_moment_gup.log) | [72 例](logs/audit_moment_gup.log) |
| [lowmix](checks/moment_lowmix.json) | — | — | — | 1/100000 | 4.8200763 | [6,554](logs/exact_moment_lowmix.log) | [72 例](logs/audit_moment_lowmix.log) |
| [ev92](checks/moment_ev92.json) | 23/25 | 0 | 5/2 | 1/100000 | 7.2972993 | [7,395](logs/exact_moment_ev92.log) | [72 例](logs/audit_moment_ev92.log) |
| [p15](checks/moment_p15.json) | 857/1000 | 3/20 | 9/4 | 1/40000 | 6.8203723 | [6,032](logs/exact_moment_p15.log) | [72 例](logs/audit_moment_p15.log) |
| [p40](checks/moment_p40.json) | 94/125 | 2/5 | 3/2 | 1/10000 | 5.9976942 | [5,017](logs/exact_moment_p40_retry.log) | [72 例](logs/audit_moment_p40.log) |
| [p70](checks/moment_p70.json) | 313/500 | 7/10 | 4/5 | 1/40000 | 5.4503416 | [5,481](logs/exact_moment_p70.log) | [72 例](logs/audit_moment_p70.log) |
| [n12](checks/moment_n12.json) | 97/100 | -3/25 | 5/2 | 1/40000 | 7.5398731 | [6,206](logs/exact_moment_n12.log) | [72 例](logs/audit_moment_n12.log) |
| [n12l](checks/moment_n12l.json) | 187/200 | -3/25 | 5/2 | 1/40000 | 7.3738535 | [6,119](logs/exact_moment_n12l.log) | [72 例](logs/audit_moment_n12l.log) |
| [n12h](checks/moment_n12h.json) | 101/100 | -3/25 | 5/2 | 1/40000 | 7.7314731 | [6,264](logs/exact_moment_n12h.log) | [72 例](logs/audit_moment_n12h.log) |
| [n24](checks/moment_n24.json) | 51/50 | -6/25 | 2 | 1/40000 | 7.2672706 | [6,380](logs/exact_moment_n24.log) | [72 例](logs/audit_moment_n24.log) |
| [n24l](checks/moment_n24l.json) | 97/100 | -6/25 | 2 | 1/40000 | 7.0692599 | [6,061](logs/exact_moment_n24l.log) | [72 例](logs/audit_moment_n24l.log) |
| [n24h](checks/moment_n24h.json) | 107/100 | -6/25 | 2 | 1/40000 | 7.4690374 | [6,293](logs/exact_moment_n24h.log) | [72 例](logs/audit_moment_n24h.log) |
| [n40](checks/moment_n40.json) | 109/100 | -2/5 | 3/2 | 1/40000 | 6.9573208 | [6,322](logs/exact_moment_n40.log) | [72 例](logs/audit_moment_n40.log) |
| [n40l](checks/moment_n40l.json) | 51/50 | -2/5 | 3/2 | 1/40000 | 6.7383432 | [5,945](logs/exact_moment_n40l.log) | [72 例](logs/audit_moment_n40l.log) |
| [n40h](checks/moment_n40h.json) | 29/25 | -2/5 | 3/2 | 1/40000 | 7.1853061 | [5,858](logs/exact_moment_n40h.log) | [72 例](logs/audit_moment_n40h.log) |
| [n60](checks/moment_n60.json) | 117/100 | -3/5 | 1 | 1/40000 | 6.5269722 | [6,380](logs/exact_moment_n60.log) | [72 例](logs/audit_moment_n60.log) |
| [n80](checks/moment_n80.json) | 251/200 | -4/5 | 7/10 | 1/40000 | 6.2452426 | [5,829](logs/exact_moment_n80.log) | [72 例](logs/audit_moment_n80.log) |

共检查 103,907 个 Bernstein 正定矩阵和 1,088 个尾部角点。各行使用同一批 72 个物理样本进行指标核对，共 1,224 次，最大误差小于 \(9.97\cdot10^{-15}\)。见[制表与核对程序](src/affine_table.py)和[统计](logs/affine_table.log)。p40 的[首次区间检验](logs/exact_moment_p40.log)在 \(\epsilon=1/40000\) 下失败，表中只使用放宽至 \(1/10000\) 后验证成功的数据。

## 2. 归结为一个实二次式

令 \(s_0=5.19704249929<s\)。在 \((5,6)\) 上代入三次多项式并用单调性即可验证。取 \(\delta=1/400,\ e=\nu_E-\delta,\ g=\nu_G-\delta\)。对任意 \(b\in\mathbb R\) 写
\[
                 H(b)=e-2bc+b^2g .
\]
由 [偏迹矩界](MOMENTS.md)、[相位界](PHASE_BOUND.md)、(2) 及 \(f\ge s\) 得到
\[
 \begin{gathered}
  .88677<v<.95087,\qquad .17863<t<.65955,\qquad
  v+t/4>(s_0-4.8200763)/.4,\\
 .08741<\nu_G<.29455-(t-.45)^2,\quad
 v(1-v)-.08804<\nu_E\le v(1-v).
 \end{gathered}                                                      \tag{4}
\]
这里用到 \(0\preceq E\preceq I\)，故 \(w\le\operatorname{Tr}(E^2x^2)\le v\)。另一方面，在当前基下
\(w\ge\operatorname{Tr}(Ex\bar E x)=v-m_0/2\)，由 Cauchy 不等式和两矩阵的 Frobenius 范数相等得到。相位界给出 \(m_0<.17608\)。此处的 \(m_0\) 可以为零。

将每行 (3) 配方，得出在这一行的斜率处
\[
     H(b)>a^2+(s_0-B)/q-(v-a-bt)^2-\delta(1+b^2).                  \tag{5}
\]
因为 \(g>0\)，只需证 \(H\) 在整个实轴严格为正，即得到 (1) 的矩阵部分。下列两种算法共享 (2) 至 (5) 及其来源，实轴覆盖步骤独立。

## 3. 由相邻斜率之间的二次插值证明

把 (4) 的外包矩形依次在 \(v,t\) 方向对半分割。记子矩形为 \([l,u]\times[T,Z]\)。若 \(u+Z/4\) 不超过 (4) 第一行右端的常数 \(d_0\)，该格为空。其余格先用 \(l\gets\max(l,d_0-Z/4)\)、\(T\gets\max(T,4(d_0-u))\) 收紧。取
\[
 L=.08741-\delta,\quad
 U=.29455-\delta-\operatorname{dist}(.45,[T,Z])^2,\quad
 V=l(1-l)-\delta .
\]
则 \(0<L<g<U,\ e\le V\)。式 (5) 在一个矩形上的下界只须将平方项取四角最大值。斜率 0 另允许用 \(u(1-u)-.08804-\delta\)，表中记作 mass。

设两个节点 \(b_1<b_2\) 分别给出 \(H(b_1)>A>0,\ H(b_2)>B'>0\)。在 \(0\le \theta\le1\) 上，
\[
 H((1-\theta)b_1+\theta b_2)
    =(1-\theta)H(b_1)+\theta H(b_2)-g\theta(1-\theta)(b_2-b_1)^2 .
\]
故 \(U(b_2-b_1)^2<(\sqrt A+\sqrt{B'})^2\) 即可覆盖整段。对最左侧负节点和最右侧正节点分别向外延伸。若 \(H(b)>A>0\)，用
\[
       H((1+z)b)=(1+z)H(b)-ze+z(1+z)b^2g,\qquad z\ge0 .
\]
只要 \(V<(\sqrt A+|b|\sqrt L)^2\)，右端就严格为正。无须截断实轴。程序对非负数作有理比较，没有计算浮点平方根。

[分割程序](src/affine_chords.py)给出 [47 个格子的分区表](checks/chord_cells.tsv)，最大深度 12，空格 1 个，其余每格列出从负尾到正尾的有序节点。见[生成日志](logs/chord_final.log)和[逐字回读](logs/chord_replay.log)。

另写的[短检查器](src/read_chords.py)只读[报告中的支撑面表](checks/affine_table.inc)与上述分区，独立核对早先各数值常数、所有矩形和二进制路径的覆盖。它另取 \(\theta=z/(1+z)\)，把每一段和尾部化为 \(A+Cz+Dz^2>0,\ z\ge0\)，检查端点和必要时的抛物线顶点。共检查 **337 个二次式**，并拒绝漏格、重格、假空格、倒置节点、缺中段、缺尾部、损坏支撑面七项篡改。见[检查记录](logs/read_chords.log)。短检查器以表内各上界成立为前提，复验这些上界仍应运行整数矩阵程序。

## 4. 用最小二乘斜率作第二次独立证明

[另一检查器](src/affine_support.py)直接求可能的最小点所在区间。若 (1) 失败，则 \(b_*=c/g\) 满足 \(H(b_*)\le0\)。以未减去 \(\delta\) 的 Gram 矩阵使用 Cauchy 不等式，在一格内写 \(\nu_G\ge L_0>\delta,\ \nu_G\le U_0,\ \nu_E\le V_0\)。于是
\[
 b_*^2g\le \frac{\nu_E\nu_G}{\nu_G-\delta}
   \le \frac{V_0 L_0}{L_0-\delta}=:J,\qquad
 |b_*|\le\sqrt{J/(L_0-\delta)} .
\]
若某一节点有 \(H(b)>A>0\)，则
\(g(b-b_*)^2=H(b)-H(b_*)>A\)。因此下列两种闭区间都可以排除，
\[
 |b-b_*|\le\sqrt{A/(U_0-\delta)}
 \quad\text{或}\quad
 |b-b_*|\le |b_*|\sqrt{A/J}.
\]
后一式按正负号解出同号区间已经足够。程序用整数平方根向内取整排除半径，对整个候选区间向外取整。对于同斜率的不同截距，在 \(v-bt\) 的区间上取若干等曲率凹抛物线的逐点最大值，其最小值只可能在端点或两抛物线的交点。还使用 [偏迹矩界](MOMENTS.md)中的两条凹二次下界和较紧的原始端点。按两坐标的相对跨度分割，最终 21 格、未排除区间 0 个，见[检验日志](logs/cov_cover_final.log)。日志中的 initial gaps 在分割之前计算。

曾额外核验[负斜率 \(-0.17\) 的支撑面](logs/exact_moment_n17l.log)。尝试用它把目标提高到 \(I/350\)，在指定深度内[最小点法](logs/cov_cover_test350.log)和[二次插值法](logs/chord_test350.log)均留下未覆盖区间。这个试探不参与 (1)，也没有给出反例。

## 5. 正交方向、联合数值域与一个内接椭圆

这里给出两个一般的线性代数推论，证明不再依赖于本问题的门。设
\[
      j(u)=(u^*Eu,u^*Gu),\quad
      \mathcal W=\{j(u):u\in\mathbb C^k,\ \|u\|=1\},\quad
      \mathbb B=\{z\in\mathbb R^2:\|z\|_2\le1\}.
\]
对任意正定 \(\Gamma\)，有
\[
 \boxed{\begin{aligned}
    2\Gamma^{1/2}\mathbb B
      &\subseteq\{j(u)-j(v'):u\perp v',\ \|u\|=\|v'\|=1\},\\
    a+\tfrac1{\sqrt2}\Gamma^{1/2}\mathbb B
      &\subseteq\mathcal W\qquad\text{对某个 }a\in\mathbb R^2 .
 \end{aligned}}                                                      \tag{6}
\]
第二行没有将椭圆中心指定为 \((v,t)\)。两行都在活动支撑内使用复单位向量，即使原门为实。

### 5.1 正交向量的可实现差

先说明二维压缩的一个事实。在一个复二维子空间上，秩一投影形如 \((I+n\cdot\sigma)/2,\ \|n\|=1\)，其正交余投影对应 \(-n\)。两期望的映射形如 \(a+Ln\)，其中 \(L\) 是实 \(2\times3\) 矩阵。因 \(L\) 有非零核，单位球面与实心球在 \(L\) 下的像相同。因此在该平面内，所有期望对构成凸集，正交对的期望差能从任一已实现的差沿直线连续缩到 0。任意两个单位向量都在至多二维的子空间内，这也证明了 \(\mathcal W\) 以及在任意复子空间上的相应集合为凸。于是任意密度矩阵的两期望都能由其支撑内的一个纯态同时实现。

取一个非零向量 \(w_0\in 2\Gamma^{1/2}\mathbb B\)，令
\[
 (\alpha,\beta)^T=\Gamma^{-1}w_0,\quad
 R=\alpha(E-vI)+\beta(G-tI),\quad Y=xRx .
\]
有 \(\operatorname{Tr}Y=0,\ (\operatorname{Tr}EY,\operatorname{Tr}GY)^T=w_0\)。由 Schatten 范数的 Hölder 不等式
\[
 \|Y\|_1\le\|\sqrt x\|_4^2\|\sqrt xR\sqrt x\|_F
       =\sqrt{w_0^T\Gamma^{-1}w_0}\le2 .
\]
故正负部 \(Y_\pm\) 具有相同的迹 \(m=\|Y\|_1/2\in(0,1]\)，且支撑正交。将 \(Y_\pm/m\) 各以支撑内的纯态匹配两期望，得到正交对，其差为 \(w_0/m\)。在这两条线的张成空间内缩到 \(w_0\) 即可。零向量的情形直接用 \(L\) 的核。证毕。

特别地，沿任意单位方向 \(n\)，可实现的差长度至少是
\(2/\sqrt{n^T\Gamma^{-1}n}>1/10\)。垂直方向上的两个期望相同。这里最后的严格号使用 (1)。[正交提取实验](src/pair_extract.py)用另一种构造复检。令 \(M,N\) 是沿 \(n\) 和垂直方向的线性组合，\(R\) 取中心化 \(M\) 对中心化 \(N\) 的最小二乘残差，则 \((R,R)_x=1/(n^T\Gamma^{-1}n)\)。对所得的两个状态 \(\rho=LL^*\)，将 \(L^*(N-\operatorname{Tr}(\rho N)I)L\) 酉对角化后再乘 Fourier 基，所有对角元都是零。故相应列归一化后均具有同一 \(N\) 期望。分别选 \(M\) 期望较大和较小的列即可。56 个随机样本和 56 个三维块直和样本各检查 12 条方向，共 1,344 对，恒等式误差小于 \(2.56\cdot10^{-15}\)。只对达到基准的直和样本要求差大于 \(0.1\)。见[记录](logs/pair_extract.log)。

### 5.2 椭圆的内接位置

令 \(D=(D_1,D_2)^T=\Gamma^{-1/2}(E-vI,G-tI)^T\)。两个新矩阵与 \(I\) 在 \((\cdot,\cdot)_x\) 下构成标准正交组。考虑它们的联合数值域。该集紧、凸，第一行保证其有非空内部。取其中最大内切圆，记圆心 \(c_0\)，半径 \(\rho\)。从圆与支撑线的接触方向可取 \(2\le N\le3\) 个单位外法向 \(n_i\)，使
\[
       \sum_i\lambda_i n_i=0,\quad \lambda_i>0,\quad\sum_i\lambda_i=1 .
\]
确实，若 0 不在接触方向的凸包中，由严格分离与方向集紧性，可将圆心向背离所有接触线的方向微移并扩大圆。取包含 0 的最小凸组合，平面上的仿射相关性保证所需方向至多三个。

置 \(b_i=\rho+n_i\cdot c_0\)，则
\(H_i=b_i I-n_i\cdot D\succeq0,\ \sum_i\lambda_i H_i=\rho I\)。
对任意正半定 \(H_i,H_j\)，\((H_i,H_j)_x\ge0\)，因它是两个正半定矩阵乘积的迹。于是
\[
 \rho^2
   =\Big\|\sum_i\lambda_i H_i\Big\|_x^2
   \ge\sum_i\lambda_i^2(1+b_i^2)
   \ge \frac{1+(\sum_i\lambda_i b_i)^2}{N}
   =\frac{1+\rho^2}{N}.
\]
所以 \(\rho\ge1/\sqrt{N-1}\ge1/\sqrt2\)。反变换得到 (6) 的第二行。这个一般线性代数常数无法改大。令 \(x=I_3/\sqrt3\)，两个对角矩阵的对角元对构成外接圆半径 \(\sqrt2\) 的中心正三角形，则 \(\Gamma=I_2\)，其内切圆半径为 \(1/\sqrt2\)。这只说明 (6) 的一般性常数尖锐。

对本问题，(1) 结合[传输方差](TRANSMISSION_VARIANCE.md)及[偏迹矩界](MOMENTS.md)给
\[
 \det\Gamma>\delta(\nu_E+\nu_G-\delta)
  >\delta(.005193080+.08741142-\delta)>(3/200)^2 .
\]
所以 \(\mathcal W\) 包含一枚短半轴大于 \(1/(20\sqrt2)\)、面积大于 \(3\pi/400\) 的椭圆。上述条件对原式的等号和严格违例同时成立，本身不能排除全部违例。

## 6. 复验顺序

先复验 [相位](PHASE_BOUND.md)、[偏迹矩](MOMENTS.md) 和 [传输方差](TRANSMISSION_VARIANCE.md) 的先决界。以下前两行对表中全部数据重做整数正定检验与原门抽检，见 [A 组](logs/replay_affine_a.log) 及 [B 组](logs/replay_affine_b.log)。在另一份有守卫的副本里运行，并保留已归档的源日志供其余命令交叉核对。

~~~sh
bash src/replay_affine.sh a >logs/replay_affine_a.log 2>&1
bash src/replay_affine.sh b >logs/replay_affine_b.log 2>&1
tags="lowmix ev92 p15 p40 p70 n12 n12l n12h n24 n24l n24h n40 n40l n40h n60 n80"
./guard.sh python3 src/affine_support.py 1/400 15 --matrix $tags
./guard.sh python3 src/affine_chords.py 1/400 14 $tags
./guard.sh python3 src/affine_table.py --replay --docs
./guard.sh python3 src/read_chords.py
./guard.sh python3 src/pair_extract.py
~~~
