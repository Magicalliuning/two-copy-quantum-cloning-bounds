# 任意酉补全、谱分离与最小反例

以下均假设交换 \(S_0\otimes I\)。本节接在 [秩一最优化](RANK_REDUCTION.md) 与 [局部证明](LOCAL_MAXIMUM.md) 后。简写 \(k=2/s\)，不再用 \(k\) 表示秩。除非另行说明，\(X\) 不必归一化。记
\[
  \mathcal L_A=\mathcal T+\mathcal V,\qquad
  \mathcal F_A(X)=s\|X\|_F^2-\langle X,\mathcal L_A X\rangle .
\]

## 1. 单个残余基向量的最佳系数

给定单位向量 \(e\)，令 \(f_e=f(A,ee^T)\)。取 \(U_e z=A(z\otimes e)\)，记
\[
 R_e=U_e^* S U_e,\quad r_e=\operatorname{Tr}R_e^2,\quad
 L_e=2-r_e=\|(I-U_e U_e^*)S U_e\|_F^2.
\]
**对所有维数，存在最佳常数 \(\lambda_*\) 使 \(s-f_e\ge \lambda_* L_e\)，且**
\[
 0.2409673525455672234<\lambda_*<0.2409673525455672235 .              \tag{1}
\]

证明如下。要求的条件等价于 \(f_e+\lambda L_e\le s\)。左侧为
\(2\lambda+(1-\lambda)(r_e+4\eta v_e)\)，其中 \(\eta=\gamma/(1-\lambda)\)。当 \(0\le\lambda\le0.241\) 时 \(\eta<\sqrt2\)，[秩一证明](RANK_REDUCTION.md) 的标量凹性仍成立。实际所需为 \(\eta^2(3t-1)<4t^3\) 对 \(t\ge1\) 成立，它由 \(\eta^2<2\) 与 \(4t^3/(3t-1)\) 递增得到。其余步骤只需 \(\eta<2\)。所以左侧精确最大值为
\[
 B(\lambda)=2\lambda+2(1-\lambda)
 \left[\eta+t+\frac{\eta^2}{16}\left(\frac1{t-1}+\frac3t\right)\right],
 \quad 4(t-1)^2(4t^2-\eta^2)=\eta^2(2t-1),\quad t>1 .
\]
极值由两列等距构造达到，\(r_e=2(\eta/[4(t-1)])^2<2\)（取等单位向量的第二分量非零）。故 \(B\) 连续严格递增。用有理数将唯一解 \(B(\lambda_*)=s\) 夹在 (1) 中。可达性同时排除任何更大常数。

**推论。** 若复对称 \(X\ne0\) 满足 \(\mathcal L_A X=\xi X,\ \xi\ge s\)，则其前两项奇异值满足
\[
 x_2\ge\lambda_* x_1,\qquad
 x_1^2\le \|X\|^2/(1+\lambda_*^2)<0.945122\|X\|^2 .
\]
当 \(\xi>s\) 时第一个不等式严格。若门在某个对称态上违例，可以为同一个门选取这样的最高本征向量。

作 Takagi 基变换后 \(X=\mathrm{diag}(x_i)\)，\(x_1\ge x_2\ge\cdots\ge0\)。将 \(R\) 按残余基而非测试位分成 \(2\times2\) 子块 \(B_{ij}=U_i^* S U_j\)，这里 \(U_i z=A(z\otimes e_i)\)。在第一个对角坐标取本征方程的实部。传输项只给出 \(4\gamma\|K e_1\|^2 x_1\)。非对角的混合项系数为 \(\operatorname{Re}\operatorname{Tr} B_{1j}^2\le\|B_{1j}\|^2\)。于是
\[
 (\xi-f_{e_1})x_1
   \le x_2\sum_{j\ne1}\|B_{1j}\|^2=x_2 L_{e_1}.
\]
若 \(L_{e_1}=0\)，单独的秩一严格界已导致矛盾。其余情形由 (1) 得证。此处只称 \(\lambda_*\) 为单列不等式的最佳系数，未声称它也是前两项奇异值比的最佳系数。

## 2. 固定六个活动列后，去掉对未用列的限制

令 \(\mathcal G\) 为标准三维活动空间，\(U_c=A_0|_{\mathbb C^2\otimes\mathcal G}\)，\(X_c=\mathrm{diag}(1,k,1)\)。\(A_0,X_0\) 与 [LOCAL_MAXIMUM.md](LOCAL_MAXIMUM.md) 中相同。设实际门的这六列为 \(U\)，并且在某个允许的基中
\[
 \|U-U_c\|_{\rm op}\le10^{-11},\qquad
 \|X_{\mathcal G}/\alpha-X_c\|_F\le10^{-9},\qquad \alpha>0 .          \tag{2}
\]
把 \(X_{\mathcal G}\) 在其余位置补零。则无论其他列如何补全，都有
\[
 \boxed{\displaystyle
 \mathcal F_A(X_{\mathcal G})\ \ge\
 \frac{\alpha^2}{4000}\|(I-UU^*)S U\|_F^2 .}                         \tag{3}
\]
特别地，秩三且满足 (2) 时 \(f\le s\)，等号当且仅当属于基变换、缩放及任意酉补全的标准等号族。零单失败正规形中的所有秩三等号点都在此列。确实，低空间是一维，\(\ell_a=\pm1\) 可通过高残余向量与对应私有向量同时变号吸收。正交的 \(t_1,t_2\) 意味着 \(q_1,q_2\) 也正交，单比特共同旋转和私有基相位可使其变成标准两轴。

### 证明

只保留活动列时，两个目标项分别只含 \(U^* S U\) 和这六列给出的传输矩阵。可以为了估计 (3) 另选补全。令 \(P=UU^*,P_c=U_c U_c^*\)，
\[
 B=UU_c^*+(I-P)(I-P_c).
\]
写 \(\eta=\|U-U_c\|_{\rm op}\)，则 \(\|B-I\|_{\rm op}\le\eta+\|P-P_c\|_{\rm op}\le3\eta\)。\(B U_c=U\)，其余列的像正交于 \(U\)。因此酉极因子 \(V\) 仍满足 \(V U_c=U\)。所有奇异值在 \(1\pm3\eta\) 内，故 \(\|V-I\|_{\rm op}\le6\eta\)。取补全 \(\widetilde A=V A_0\)，则 \(\|\log(A_0^*\widetilde A)\|_{\rm op}\le12\eta<10^{-9}\)。对 \((\widetilde A,X_{\mathcal G}/\alpha)\) 使用局部定理。

局部证明的规范化坐标记作 \(W'=W_N+W_a,\ X'=X_0+Y'\)，\(\zeta=(W_a,Y')\)，并有实缩放 \(e^u,\ |u|\le80\cdot10^{-9}\)。记 \(\Pi\) 为 \(X'\) 的像空间投影，\(\Pi_0\) 为 \(X_0\) 的对应投影。两矩阵同秩三，\((I-\Pi)X_0=-(I-\Pi)Y'\)，所以
\[
 \|\Pi-\Pi_0\|_F=\sqrt2\,\|(I-\Pi)\Pi_0\|_F
 \le(\sqrt2/k)\|Y'\|_F .
\]
交换压缩 \(R'\) 在 \(W_N\) 单独作用时的对应值记为 \(R_N\)。因 \(W_N\) 仅在补全上作用，\(R_N\) 保持 \(I_2\otimes\Pi_0\) 的像空间。酉指数的线段积分给出 \(\|R'-R_N\|_F\le2\|W_a\|_F\)。将 \(I_2\otimes\Pi\) 与 \(I_2\otimes\Pi_0\) 各比较两次，得到
\[
 \|(I-UU^*)SU\|_F
 =\|(I-I_2\otimes\Pi)R'(I_2\otimes\Pi)\|_F
 \le 2\|W_a\|_F+(4/k)\|Y'\|_F
 < 16\|\zeta\|_\triangle
\]
（最后一步在 \(\zeta=0\) 时改用等号）。第一步等号因为活动像的交换逸出范数在允许的变换下不变。结合局部证明的估计并还原缩放，
\[
 \mathcal F_A(X_{\mathcal G})
 \ge\alpha^2 e^{-2u}\big(3/40-10000\cdot641\cdot10^{-9}\big)
            \|\zeta\|_\triangle^2 .
\]
因 \(e^{-2u}\ge1-160\cdot10^{-9}\)，得到 (3)。所有具有严格符号的常数见 [有理核验](src/exact_isolation.py) 和 [日志](logs/exact_isolation.log)。

## 3. 排除小尾部和任意补全造成的越界

设 \(X=X_{\mathcal G}\oplus X_N\) 为对称矩阵，并在 (2) 之外满足
\[
                  \|X_N\|_{\rm op}\le\alpha/10000.                   \tag{4}
\]
尾部可有任意秩，未限制它的 Frobenius 范数。写 \(L=\|(I-UU^*)SU\|_F^2\)。由分块矩阵的 Frobenius 内积，
\[
 \left|\langle X_{\mathcal G},\mathcal L_A X_N\rangle\right|
 \le\|X_{\mathcal G}\|_{\rm op}\|X_N\|_{\rm op} L .                  \tag{5}
\]
传输项在这两个块之间的矩阵元为零。对混合项，把每个 \(R_{ij}\) 从 \(N\) 到 \(\mathcal G\) 的块记为 \(B_{ij}\)。则对应项至多为 \(\|X_{\mathcal G}\|_{\rm op}\|X_N\|_{\rm op}\|B_{ij}\|_F\|B_{ji}\|_F\)，求和后用二项均值不等式及 \(\sum\|B_{ij}\|_F^2=L\)。

1. 若 \(X\) 是 \(\mathcal L_A\) 的本征向量，且本征值 \(\xi\ge s\)，则 \(\xi=s\)，\(L=0\)，且头部本身为精确等号点。证明是将方程与 \(X_{\mathcal G}\) 取内积，
   \[
    (\xi-s)\|X_{\mathcal G}\|^2+\mathcal F_A(X_{\mathcal G})
       =\operatorname{Re}\langle X_{\mathcal G},\mathcal L_A X_N\rangle .
   \]
   右侧由 (4)、(5) 严格小于 (3) 的下界，除非 \(L=0\)。若尾部非零，它也在自身的 Rayleigh 商上取等。无需预设低秩问题已全解。
2. 即使不假定本征方程，由 (3) 至 (5)，只要 \(X_N\) 不违例，整个 \(X\) 就不违例。这里交叉项加倍仍小于 (3) 的系数。因而最小秩违例不能满足 (2)、(4)。当尾部秩至多一时，秩一严格界自动满足该条件。特别在 \(m=4\) 时所有酉补全均已覆盖。

这两条结论允许 \(m_0>0\)。它们仍要求头部在指定邻域内，无法据此断言所有达到 \(s\) 的稠密门都有这样的头部。
