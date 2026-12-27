# 达到边界所需的两个交换子下界

考虑任意有限维、实或复的无符号门，在正 Takagi 支撑上写 \(X=x>0,\operatorname{Tr}x^2=1\)。
取 \(R=A^*SA,\ P=(I-R)/2,\ G=\operatorname{Tr}_{\rm test}P,\ D=I_2\otimes x\)。
在这个支撑上 \(R\) 是厄米压缩，未必酉。成立
\[
 \begin{aligned}
   f-\|Gx-xG\|_F^2&\le 5.1901197,\\
   f-\tfrac7{100}\|DR-RD\|_F^2&\le 5.186727 .
 \end{aligned}                                                     \tag{1}
\]
所以对任意 \(f\ge s\)，
\[
 \boxed{\displaystyle
   \|Gx-xG\|_F^2>0.00692279,\qquad
   \|DR-RD\|_F^2>0.14736427,\qquad
   \|DP-PD\|_F^2>0.03684106 .}
\]
没有用到 \(P\) 部分转置为正或 \(E=K^*K\) 是投影的假设。第一式特别排除了 \(x\) 与 \(G\) 共同对角的情形，第二式证明即使 \(P\) 的部分转置有很大的负部，交换子仍须远离零。

## 1. 不用相位乘子的先验解释

把 \(R\) 按两个残余指标分成 \(2\times2\) 块 \(B_{jl}\)。有
\(r=\sum_{jl}x_jx_l\operatorname{ReTr}B_{jl}^2\)，且
\(\left|\operatorname{Tr} B_{jl}^2\right|\le\|B_{jl}\|_F^2\)。
对每个 \(t>0\)，在同一门上取未归一化平坦态
\(x(t)_{jj}=1_{\{x_j^2\ge t\}}\)。
将[平坦谱上界](OUTPUT_PROJECTION.md)乘以态的平方范数，对 \(t\) 积分。对角权重的积分仍是 \(x_j^2\)，故保留了 \(v\)。交换部分的积分权重是 \(\min(x_j^2,x_l^2)\)，从而
\[
 f\le 5.1786707+
 \sum_{jl}\min(x_j,x_l)|x_j-x_l|\|B_{jl}\|_F^2
 \le 5.1786707+\sqrt2\,\|DR-RD\|_F .
\]
最后一步用 Cauchy 不等式及 \(\sum_l\|B_{jl}\|_F^2\le2\)。该式解释了不同奇异值之间必须产生交换耦合。精确的二次支撑式 (1) 给出更大的必要幅度。

## 2. 连续相位的二次修正

沿用[物理 Gram 坐标](PHYSICAL_DUAL.md)和[连续相位矩阵](PHASE_BOUND.md)。令
\[
 q=p-(V_{00}+V_{11})/2,\quad
 Z_G=qq^T,\quad Z_R=\sum_{ij}V_{ij}V_{ij}^T .
\]
两个 \(Z\) 都是正半定矩阵，且 \(FZF=Z\)。对实部、虚部求和，
\(\sum_\sigma\langle Z_G,M_{jl}^\sigma\rangle=|G_{jl}|^2\)，
\(\sum_\sigma\langle Z_R,M_{jl}^\sigma\rangle=\|B_{jl}\|_F^2\)。
在相位证明的 \(K_\sigma(\theta)\) 中加入
\[
      \eta (e^\theta+e^{-\theta}-2)\, Z .
\]
用 \(x_j x_l\) 加权时，标量权重恰好为 \(\eta(x_j-x_l)^2\)。故余项非负即给
\(f-\eta\|[x,G]\|^2\le T+8\epsilon\) 或 \(f-\eta\|[D,R]\|^2\le T+8\epsilon\)。无穷尾部舍去的逆指数矩阵依然为正半定。取 \(\epsilon=1/100000\)，结果如下。

| 矩阵及 \(\eta\) | \(T\) | 正定 Bernstein 矩阵 | 尾部角点 | 72 个物理样本最大误差 |
|---|---:|---:|---:|---:|
| [\(Z_G,1\)](checks/comm_g1.json) | 5.1900397 | [7,134](logs/exact_comm_g1.log) | 64 | [<9.30e−15](logs/audit_comm_g1.log) |
| [\(Z_R,0.07\)](checks/comm_r07.json) | 5.186647 | [6,496](logs/exact_comm_r07.log) | 64 | [<9.65e−15](logs/audit_comm_r07.log) |

[整数检查](src/exact_commutator.py)直接重建物理坐标矩阵和三次根的下端，向下截取必要下界。[数值核对](src/comm_audit.py)从门的四块直接构造 \(G,R\)，对两个对易式和相位余项逐一收缩。第一节为独立证明，不依赖本节的乘子。

~~~sh
for tag in g1 r07
do
    ./guard.sh python3 src/exact_commutator.py "checks/comm_$tag.json" 1/100000
    ./guard.sh python3 src/comm_audit.py "checks/comm_$tag.json" 1/100000
done
~~~

