# 负压缩的偏迹均值、中心二阶矩和谱宽

本节给出正 \(m_0\) 与零 \(m_0\) 都适用的必要条件。设 \(S=S_0\otimes I\)，任意有限维实门或复门。取正 Takagi 基，令 \(X=x\)，\(\operatorname{Tr}x^2=1\)，只保留活动支撑。沿用[单态压缩分析](SINGLET.md)的 \(G=\operatorname{Tr}_{\rm test}(U^*\Pi_-U)\)，记
\[
 t=\operatorname{Tr}Gx^2,\quad y=\operatorname{Tr}GxGx,\quad
 u=y-t^2=\|\sqrt{x}(G-tI)\sqrt{x}\|_F^2 .
\]
注意 \(y\) 中两次都是 \(G\)，并未将其中一次替换成 \(\bar G\)。有 \(0\preceq G\preceq2I\)。以下结论对任意达到或超过比较基准的态成立，无须取本征态。
\[
 \boxed{\quad f\ge s\quad\Longrightarrow\quad
 0.17863388<t<0.65954068,\qquad u>0.08741142.\quad}                    \tag{1}
\]
特别地，\(G\) 在活动支撑上的谱直径必须大于 \(0.59\)，且最小本征值小于 \(0.594331\)。独立的[单态压缩界](SINGLET.md)给出最大本征值大于 \(0.83\)。

## 1. 如何增加矩约束

采用[相位证明](PHASE_BOUND.md)的物理坐标，\(p\) 是恒等约束向量，令
\[
 q=p-(V_{00}+V_{11})/2 .
\]
因为 \(R=I-2U^*\Pi_-U\)，\(q\) 在无权块 \(C_a^*C_b\) 中恰好收缩为 \(G\)。因此
\[
        t=p^THq,\qquad y=q^THq .
\]
引入 \(a t+b y\)，只需在相位证明的 \(C'\) 中增加 \(a(pq^T+qp^T)/2+bqq^T\)。其余恒等式和任意谱比的连续正定性证明不变。

| 目标 | 有理上界 | Bernstein 正定矩阵数 | 全部乘子 | 零浮点验算 | 物理复核 |
|---|---:|---:|---|---|---|
| \(f+0.15t\) | 5.2959736 | 10,266 | [数据](checks/moment_thi.json) | [证明](logs/exact_moment_thi.log) | [72 例](logs/audit_moment_thi.log) |
| \(f-0.11t\) | 5.1796603 | 7,308 | [数据](checks/moment_tlo.json) | [证明](logs/exact_moment_tlo.log) | [72 例](logs/audit_moment_tlo.log) |
| \(f-0.18t\) | 5.1648884 | 8,120 | [数据](checks/moment_t18.json) | [证明](logs/exact_moment_t18.log) | [72 例](logs/audit_moment_t18.log) |
| \(f+0.25t-0.45y\) | 5.1880063 | 7,308 | [数据](checks/moment_v25.json) | [证明](logs/exact_moment_v25.log) | [72 例](logs/audit_moment_v25.log) |

四组各有 64 个无穷尾部角点，均取 \(\epsilon=1/200000\)，表内上界已包括 \(8\epsilon\)。[独立物理程序](src/moment_audit.py)逐项计算反对称输出的 Gram 矩阵，核对原始矩、相位恒等式及乘积重排。复核使用相同的固定样本集，最大残差小于 \(9.6\cdot10^{-15}\)。

## 2. 从四条线性界得出必要条件

记 \(a_0=(s-5.1648884)/0.18,\ b_0=(5.2959736-s)/0.15\)。当 \(f\ge s\) 时，第一、三行给 \(a_0\le t\le b_0\)。第二行是保留的较早界。第四行给
\[
  u\ \ge\ \frac{s-5.1880063+0.25t}{0.45}-t^2 .                       \tag{2}
\]
另由[交换矩估计](SINGLET.md) \(r\le 2-4t+4y\)，以及[传输上界](PHASE_BOUND.md) \(v\le3.5493887-s/2\)，有
\[
  u\ \ge\ t(1-t)-d,\qquad
  d=\frac{2-s+4\gamma(3.5493887-s/2)}4<0.10696556 .                  \tag{3}
\]
在 \([a_0,0.37]\) 使用 (2)，在 \([0.37,b_0]\) 使用 (3)。两个右端均为凹二次函数，分别只需检查区间两端。[有理数复核](src/moment_support.py)使用外扩端点，得到四个下界向下截到九位小数依次为
\(0.087411425,0.088735998,0.126134442,0.117581216\)。见[日志](logs/moment_support.log)。

记 \(\ell,L\) 为活动支撑上 \(G\) 的最小和最大本征值。有
\[
 u+\tfrac12\|Gx-xG\|_F^2
      =\operatorname{Tr}G^2x^2-t^2\le(L-t)(t-\ell).
\]
最后一步只需将 \((G-\ell I)(LI-G)\succeq0\) 与 \(x^2\) 取迹。因此 \(L-\ell\ge 2\sqrt{u}>0.59\)。又
\(\ell\le t-u/(2-t)\)，把 \(u\) 换为 (1) 的下界后，右端在上述 \(t\) 区间严格递增，代入右端点得所述上界。此证明没有假设 \(G\) 与 \(x\) 可交换。

## 3. 复验

~~~sh
for tag in thi tlo t18 v25
do
    ./guard.sh python3 src/exact_moment.py "checks/moment_$tag.json" 1/200000
    ./guard.sh python3 src/moment_audit.py "checks/moment_$tag.json" 1/200000
done
./guard.sh python3 src/moment_support.py
~~~

前两项分别给出有限矩阵证明和指标核对。最后一项使用经过验证的相位传输上界，核对有理数交集。

