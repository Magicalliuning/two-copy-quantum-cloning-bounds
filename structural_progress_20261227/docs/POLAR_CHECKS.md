# 保存门的精确酉极因子与物理得分上界

本节解释怎样处理数值搜索中 \(10^{-14}\) 量级的表观超额。每个离散置换本身是精确正交矩阵，可用[分块置换定理](STRUCTURE.md)。对连续门，十进制文本按精确十进制有理数读入，二进制文件逐实部和虚部按 binary64 位值读入。原始数值矩阵一般不严格酉。我们对每个矩阵取**精确酉极因子**，直接证明这个可行门对全部态的上界。该过程不需要把保存的态也有理化。

## 1. 一般四门与端点消元

按 [物理空间检查程序](src/full_space.py) 的顺序写四个酉门为 \(A=U_p,B=U_q,C=V_p,D=V_q\)。用 \(J_0,J_1,J_p,J_q\) 表示四个归一化 Bell 等距列映射，记 \(\mathcal J=[J_0,J_1,J_p,J_q]\)。实际游戏算子为 \(\mathcal J\mathcal J^*/4\)，最高得分 \(W\) 满足
\[
 16W=\lambda_{\max}(4\mathcal J^*\mathcal J).
\]
记 \(S\) 为物理交换，\(K_U=\frac12\sum_i(\langle i|\otimes I)U_i,\ E_U=K_U^*K_U\)。再记
\[
 \mathcal T=\sum_{ij}(A_i^*B_j)\otimes(C_j^*D_i),\qquad
 V_p(g)=2g(E_A\otimes I+I\otimes E_{SC}),\quad
 V_q(g)=2g(E_{SB}\otimes I+I\otimes E_D).
\]
令 \(F_{ij}=2J_i^*J_j\)，行 \(i=0,1\)，列 \(j=p,q\)。同一顺序排列端点的自由坐标，有
\[
 4\mathcal J^*\mathcal J-4I =
 \begin{pmatrix}
 J&2F\\2F^*&\begin{smallmatrix}0&\mathcal T\\ \mathcal T^*&0\end{smallmatrix}
 \end{pmatrix},\qquad
 J=\begin{pmatrix}0&I\\I&0\end{pmatrix}.
\]
对 \(sI-J\succ0\) 作 Schur 补。因 \(J^2=I\)，消去端点增加的混合块至多为
\[
 4F^*(sI-J)^{-1}F
 \preceq\gamma F^*F
 \preceq2\gamma\,\operatorname{diag}_j\bigg(\sum_i F_{ij}^* F_{ij}\bigg).
\]
第二步使用 \(\|u+v\|^2\le2\|u\|^2+2\|v\|^2\)。例如第一列的两个收缩分别在 Alice 第一物理位、Bob 第二物理位取迹，另一侧保留等距门。其平方之和就是 \(E_A\otimes I+I\otimes E_{SC}\)。第二列交换两物理位的角色。故只需验证
\[
 \mathcal L(g)=
 \begin{pmatrix}V_p(g)&\mathcal T\\ \mathcal T^*&V_q(g)\end{pmatrix}
 \prec sI,\qquad g\ge\gamma=\frac4{s-1}.
 \tag{1}
\]
这样即得 \(W<(4+s)/16\)。同时，任何非零混合向量的 \(f\) 都严格小于 \(s\)。若只得到半正定上界，则两个结论都改为非严格不等式。

在对称分支 \(A=D=U,B=C=SU\)，对两个混合向量取和差后只需验 \(V(g)\pm\mathcal T\)。每个矩阵还与残余两因子的交换对易。在对称和反对称子空间，取列
\((e_{ij}\pm e_{ji})/\sqrt2\)，分别限 \(i\le j\)、\(i<j\)。若 \(i=j\)，对称列范数为 \(\sqrt2\)，不作额外归一化。合同矩阵元素因此均为有理组合，单位阵的对应元素是 2。四项均通过才能判定上界。

## 2. 用有理数包住极因子

把每个输入记为 \(A_0\)，阶数 \(n\le48\)。以整数行和逐个验证
\[
 H=A_0^*A_0-I,\qquad
 \|H\|_{\rm op}\le
       \max_i\sum_j(|\Re H_{ij}|+|\Im H_{ij}|)<2^{-40}.
\]
因而 \(U=A_0(I+H)^{-1/2}\) 唯一且酉。令 \(Q=2^{176}\)，以 \(1/Q\) 网格分别向下取整实、虚部，计算
\[
 \widetilde U=\left\lfloor A_0(I-H/2+3H^2/8-5H^3/16)\right\rfloor_Q .
\]
由二项级数的系数绝对值至多 1、\(\|A_0\|<2\) 与网格误差，
\[
 \|U-\widetilde U\|_{\rm op}
 \le 4\cdot2^{-160}+96\cdot2^{-176}<\delta=2^{-156}.
\]
同时程序检查 \(\widetilde U^*\widetilde U-I\) 的行和小于 \(2^{-150}\)。以三次多项式整数二分求 \(s^-=\lfloor sQ\rfloor/Q\)。取
\(g=(1+\lfloor4Q/(s^- -1)\rfloor)/Q\)，逐项检查 \(0<\gamma<g<1\)。

由三角不等式，\(K_U\) 的误差至多 \(\delta\)。每个 \(E_U\)、\(A_i^*B_j\) 或 \(C_j^*D_i\) 误差至多 \(3\delta\)。故两个对角代价块的误差至多 \(12\delta\)。张量积的四个加项各自误差至多 \(15\delta\)，整个混合矩阵的误差至多 \(72\delta\)。对称和反对称合同后至多 \(144\delta<2^{-144}\)。一般四门不作合同，也可用同一余量。

## 3. 有向取整与严格正定

对 \(s^- I-\mathcal L(g)\) 使用上述有理近似和必要的合同。上三角每个实、虚分量向下取整到 \(1/Q\)，严格按共轭补下三角。在对角线上减去 \(2^{-144}+2n'/Q\)，其中 \(n'\) 为待验子矩阵阶数。取整误差的最大绝对行和小于 \(2n'/Q\)，故所得矩阵是严格的半正定序下界。

乘 \(Q\) 后作整数消元。对于正主元 \(d\) 及其所在行的右侧元素 \(a_j\)，将余块第 \(j,k\) 项减去 \(\overline{a_j}a_k/d\) 的实、虚部分分别向下取整所得值，另从余块对角线减去 \(2(n'-i)\)，其中 \(i\) 从 0 开始。由同一行和估计，该整数矩阵不大于精确 Schur 补。每个主元严格为正即证明 (1)。日志中的最小主元二进制阶只用于诊断消元过程，**不能用作最小特征值的下界**。

[对称分支](src/exact_near.py)和[一般四门](src/exact_four.py)使用 [GMP 内核](src/near_schur.c)。[对照日志](logs/near_test.log)包含 60 个任意精度实复正定和篡改算例，比较 GMP 内核与 Python 整数逐项消元的最小主元阶或首次失败位置。另对一份复数 \(m=4\) 原始样本检查四个子空间。一般四门也逐个用 Python 整数重复消元。

## 4. 复算命令

下列命令在指定 WSL2 目录运行。原始守卫有本次任务的绝对时限，时限之后不会启动计算。数据与输出清单见[最终报告](RESULT.md)。

~~~sh
bash src/build_near.sh
./guard.sh python3 -u src/exact_near.py test
./guard.sh python3 -u src/exact_near.py group 0 2
./guard.sh python3 -u src/exact_near.py group 1 2
./guard.sh python3 -u src/exact_near.py checks/lift_opposite.npz checks/lift_original.npz
./guard.sh python3 -u src/exact_four.py
./guard.sh python3 -u src/exact_four.py audit
~~~


## 5. 全体核验结果

| 文件组 | 核验数 | 精确处理 |
|---|---:|---|
| [对称分片 0](logs/near0.jsonl) | 82 | 四个子空间均严格通过，含一份额外的比例门 |
| [对称分片 1](logs/near1.jsonl) | 81 | 四个子空间均严格通过 |
| [无符号移植](logs/near_lifts.jsonl) | 2 | 四个子空间均严格通过 |
| [一般四门](logs/four_polar.jsonl) | 23 | 均通过，GMP 与 Python 整数消元结果一致 |
| [普通及带符号置换](STRUCTURE.md) | 14 | 核对排列和列符号后按定理直接给出非严格上界 |

[覆盖检查](src/report_polar.py)逐个比对文件路径。去掉额外的 [ratio_float](checks/ratio_float.npz)，187 份连续门加 14 份置换，恰好覆盖 201 个独立全物理样本。见[汇总数据](checks/polar_stats.json)和[检查日志](logs/report_polar.log)。两个片段分别见[结束记录 0](logs/near0.err)与[结束记录 1](logs/near1.err)。一般四门另作 \(23\times4\) 个随机混合向量的独立物理收缩，[最大误差](logs/four_polar_audit.log)小于 \(1.34\cdot10^{-15}\)。

201 份中，有 41 份 \(W_{\rm float}\) 严格大于同样舍入成双精度的基准值。若将每个 binary64 数按原位值精确展开，直接和代数基准比较，则为 75 份。额外 34 份与舍入基准是同一个浮点数。最大表观超额来自[连续 m=14，种子 5511](data/base_cont_14_0_5511.txt)，为 \(W_{\rm float}=0.5748151562056548\)，原始门正交误差约 \(7.37\cdot10^{-14}\)。这些数字用于说明误差来源。可行门的判断依据是 (1) 和置换定理。

[解析等号族](DENSE_EQUALITY.md)用实数或复数的精确表达。将等号门转基后以有限精度保存，会引入很小的偏离。对这些舍入文件的精确极因子证明严格不等式，与原来解析门有精确等号相容。这里也没有给每个有限精度文件周围所有邻近酉门作无条件断言。
