# 负号反例能通过增加私有空间移植吗？

本节只研究保持交换压缩的移植。输入 [signed_input.json](checks/signed_input.json) 是 12 月 24 日自己的 Cayley 有理样本，\(S_-=S_0\otimes\operatorname{diag}(-1,1)\)，其 \(8\times8\) 矩阵为 \(A_*\)。记
\[
 R_*=A_*^*S_- A_*,\qquad P_0=(I-R_*)/2,\quad P_1=I-P_0.
\]
以下所有待检验的目标模型都使用 \(S_0\otimes I\)。

**排除定理。** 对任意维的目标门，只考察含 \(X\) 支撑的残余子空间 \(\mathcal H\)。把门限制到 \(\mathbb C^2\otimes\mathcal H\) 得等距映射 \(U_0\)，令 \(P=U_0^*(I-S)U_0/2\)。在某个共同残余基下令 \(P_*\) 为任意有限个 \(P_0,P_1\) 的直和，直和标签放在残余因子上。

* 当 \(P=P_*\) 时，对任意复对称 \(X\)，有 \(f=r+4\gamma v<5.0511\)。
* 甚至当 \(\|P-P_*\|_{\rm op}\le1/100\) 时，也有 \(f<s_2-1/125\)。对应的交换压缩 \(I-2P\) 可以有 \(1/50\) 的算子范数误差。
* 只对原样本及其相反号的单个交换压缩，若同时保持原 \(X\)，可分别加强到 \(f<4.517925186,\ f<4.518050578\)。

原 \(n_{\rm neg}=1\) 样本在其本来的交换下仍有 \(f>s_2+0.0044\)。上面的间隙表明，换成无私有符号翻转的交换时，仅用更大的空间实现同一个压缩会损失相当多的传输量。结论不涉及远离这两类压缩及其直和的门。

## 1. 传输量的对偶界

本节归一化 \(\|X\|_F=1\)，不要求 \(X\) 已对角化。记 \(D=I_2\otimes X\)，\(B=D^*PD,\ T=D^*D\)，\(\Phi(V)=2I_2\otimes\operatorname{Tr}_1 V-V\)。对任意正定矩阵 \(V\)，若 \(U=4I-\Phi(V)\) 也正定，则
\[
 2v\le \operatorname{Tr}B Q+\operatorname{Tr}(T-B)W,
 \qquad Q=U^{-1},\quad W=V^{-1}. \tag{1}
\]
事实上，对任意两个矩阵 \(A,B'\) 和正定 \(L\)，有
\(2\operatorname{Re}\operatorname{Tr}(B'^*A)\le
\operatorname{Tr}(A^*A L^{-1})+\operatorname{Tr}(B'^*B' L)\)。
在 [秩约化](RANK_REDUCTION.md) 的 \(\Pi_-,\Pi_+\) 两个空间分别用 \(L=U,V\)。由 \(\Phi\) 的自伴性，包含测试矩阵的项合为
\(\operatorname{Tr} C(U+\Phi(V))=4\operatorname{Tr} C\)，与配方的负项相消。这直接证明 (1)，无须假设存在最优对偶解。

## 2. 任意重数的有限证书

对两种残余块 \(a=0,1\) 分别使用 [multi_10000.json](checks/multi_10000.json) 内的整数矩阵除以 10000 作为 \(V_a\)。由 (1) 构造 \(U_a,Q_a,W_a\)。直和上的 \(V\) 就取相应直和。记 \(R_a=I-2P_a\)；下标 \(ij\) 表示按测试位截出的 \(4\times4\) 块。对一对残余块，定义实对称矩阵
\[
 \begin{aligned}
 L_{ab}(g)={}&\sum_{ij} (R_a)_{ij}\otimes(R_b)_{ji}\\
 &+2g\sum_{ij}\left[(P_a)_{ij}\otimes (Q_b)_{ij}
              +(I-P_a)_{ij}\otimes (W_b)_{ij}\right],\\
 M_{ab}(g)={}&\tfrac12(L_{ab}(g)+F L_{ba}(g)F),
 \end{aligned}
\]
这里 \(F(u\otimes v)=v\otimes u\)。式中第一行来自混合项，第二行正是 (1) 按行向量化的结果。例如 \(\operatorname{Tr}X_{ab}^*(P_a)_{ij}X_{ab}(Q_b)_{ji}\) 的右张量因子是 \((Q_b)_{ji}^T=(Q_b)_{ij}\)。\(X_{ba}=X_{ab}^T\) 允许交换平均。两类输入矩阵均实，因此对复向量同样适用。

取三次根下端点 \(l\) 与 \(g=4/(l-1)>\gamma\)。传输量及其对偶上界非负。[零浮点检验器](src/exact_lift_bound.py) 从原始 Cayley 整数重建 \(P_a\)，逐一验证
\[
 U_a,V_a\succ0,\quad \tfrac{145}{100}I\pm(Q_a-W_a)\succ0,\qquad
 \tfrac{50511}{10000}I_{16}-M_{ab}(g)\succ0\quad (ab=00,01,11).
\]
三种块对都在全 \(16\) 维过关，所以即使同一类型有多份，跨副本矩阵块本身不对称也可直接使用。精确 Schur 消元中三个最小主元分别大于 \(0.00010810,\ 0.00015519,\ 0.00073467\)。[日志](logs/exact_lift.log) 另含 4 个篡改测试。这里的数值求解仅用于寻找正定矩阵，验证不调用优化库。

## 3. 扰动

\(\|P-P_*\|_{\rm op}\le\delta\) 意味着两个交换压缩之差至多 \(2\delta\)。它们的算子范数至多 1，\(\|D\|_F=\sqrt 2\)，\(J\) 为等距变换。将混合项写为 \(\langle (I-2P)D,J((I-2P)D)\rangle\)，相减得绝对值至多 \(8\delta\)。沿用同一对偶矩阵，(1) 右侧的变化至多
\[
 |\operatorname{Tr}D^*(P-P_*)D(Q-W)|\le 2\delta\|Q-W\|_{\rm op}.
\]
所以 \(f<5.0511+(8+4g\cdot1.45)\delta\)。代入 \(1/100\) 给出所述间隙。

## 4. 保持原 \(X\) 的更小界

只需用 [正向](checks/dual_original.json) 和 [反向](checks/dual_opposite.json) 两个有理 \(V\)，把原 \(X\) 代入 (1) 并除以其精确平方范数即可。两种符号的传输量分别小于 \(0.726368750,\ 0.726401643\)。独立极分解构造在无符号模型得到 \(0.72635823388679,\ 0.72635714048470\)，这是可达的数值下界。两种方向的数值与解析验证见 [构造日志](logs/reduced.log) 和 [有理检验日志](logs/exact_lift.log)。

