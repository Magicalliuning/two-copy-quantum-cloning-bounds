# 秩约化 · 消去门和私有维数

取 \(s=s_2,\gamma=4/(s-1)\)，全程 \(S\) 只交换两物理比特。使用 [统一定义](STRUCTURE.md) 中的 \(r,v\)。本节给出与“在所有有限维中找反例”等价、只依赖于态的秩的变分问题，并精确解出秩一情形。没有将小秩检查外推至任意秩。

## 1. 每个秩只需两个正矩阵

将复对称 \(X\) 作 Takagi 分解。把对应的酉矩阵吸收到 \(A\) 的输入残余因子，去掉零奇异值。设剩下的是 \(x=\mathrm{diag}(x_1,\ldots,x_k)>0,\ \operatorname{Tr}x^2=1\)。此处 \(k\) 专指秩。只需考察一个等距映射
\[
 U:\mathbb C^2\otimes\mathbb C^k\longrightarrow
 \mathbb C^2\otimes\mathbb C^2\otimes\mathbb C^p .
\]
按测试位将其写为 \(U_0,U_1\)。令 \(\Pi_-=(I-S)/2,\ \Pi_+=I-\Pi_-\)，设
\[
 P=U^*\Pi_-U,\quad D=I_2\otimes x,\quad B=DPD,\quad T=D^2,\quad R=I-2P .
\]
因此 \(0\le P\le I_{2k}\)。压缩后的 \(R\) 不一定是对合。用 \(J\) 表示仅转置残余指标。直接展开
\[
 r=\langle RD,J(RD)\rangle_F
    =2-4\operatorname{Tr}B+4\operatorname{Tr}(P\,J B).
\]
最后一项的写法用到了 \(x\) 为实对角。定义根保真度
\(F(B,C)=\|\sqrt{B}\sqrt{C}\|_1\)，下标 1 表示奇异值之和，及
\[
 \Phi(C)=2I_2\otimes\operatorname{Tr}_1 C-C .
\]
对 \(C\ge0\)，\(\Phi(C)\ge0\)。这也可由 \(\Phi(C)=\sum_{\alpha=1}^3(\sigma_\alpha\otimes I)C(\sigma_\alpha\otimes I)\) 看出。

**秩约化定理。** 固定 \(x,P\)，允许所有有限私有维数后，最大传输量精确等于
\[
 V_x(P)=
 \max_{C\succeq0}\left\{F(B,C)+F(T-B,\Phi(C))-2\operatorname{Tr} C\right\}. \tag{1}
\]
每个 \(B,C\) 都为 \(2k\) 阶。此最大值只需要 \(p=2k\)，即原问题的 \(m=4k,\ A\in U(8k)\)。由此无私有符号翻转的全维不等式等价于对任意 \(k,x,P\) 证明
\[
 \operatorname{Tr}B-\operatorname{Tr}(P\,J B)+
 \gamma(1-V_x(P))\ \ge\ (2+4\gamma-s)/4 . \tag{2}
\]
特别地，若存在秩 \(k\) 违例，则总存在残余维数 \(4k\) 的违例。

### 证明

用 \(Z\) 遍历从 \(\mathbb C^k\) 到 \(\mathbb C^2\otimes\mathbb C^p\) 的矩阵，写 \(Z=\binom{Z_0}{Z_1}\)。平方配方给出
\[
 \|Kx\|^2=\max_Z\left\{\operatorname{Re}\operatorname{Tr}\big[(I_2\otimes Z)^*UD\big]-\|Z\|^2\right\}.
\]
将两矩阵按 \(\Pi_\pm\) 分开。\(UD\) 的两块列 Gram 矩阵为 \(B,T-B\)，\(I_2\otimes Z\) 的两块列 Gram 矩阵为
\[
 C=\tfrac12[Z_1,-Z_0]^*[Z_1,-Z_0],\qquad
 I_2\otimes Z^*Z-C=\Phi(C),
\]
且 \(Z^* Z=2\operatorname{Tr}_1 C\)。所以 \(\|Z\|^2=2\operatorname{Tr} C\)。当 \(p=2k\) 时，每个 \(2k\) 阶 \(C\ge0\) 都能如此表示。

对列 Gram 矩阵为 \(M,N\) 的两矩阵，允许其中一个在目标空间任意酉旋转后，其实内积的最大值为 \(F(M,N)\)。证明只需极分解和奇异值分解，即把交叉乘积的左、右奇异基对齐。这里两个符号空间的维数分别为 \(p,3p\)，在 \(p=2k\) 时都足够容纳所有列 Gram 矩阵的秩。分别对齐互不干扰。由此得到的两块叠合成矩阵 \(L\)，满足 \(L^*L=T\)，令 \(U=LD^{-1}\) 就实现了指定的压缩 \(P\)。最后补全到酉矩阵即可。固定 \(P\) 的等距集合紧，平方配方中最优 \(Z=Kx\) 有界，故最大值存在。证毕。

另一种等价写法用 \(d_B^2(M,N)=\operatorname{Tr}(M+N)-2 F(M,N)\)：
\[
 1-V_x(P)=\tfrac12\min_{C\ge0}\{d_B^2(B,C)+d_B^2(T-B,\Phi(C))\}.
\]
这是一般门仍需解决的矩阵不等式。对固定 \(x,P\)，(1) 可用两个正半定块矩阵分别表示两个根保真度。外层对 \(x,P\) 仍有非凸项。

## 2. 秩一的精确最大值

秩一时 \(x=(1)\)，\(U\) 只有两列，\(R=U^*SU\) 是 \(2\times2\) 厄米压缩。将输入测试基和两物理基同时旋转，不改变传输范数和 \(r\)。可令 \(R=\mathrm{diag}(a_0,a_1)\)，则 \(r=a_0^2+a_1^2\)。

任选残余单位向量 \(z\)。理想列 \(u_i=|i\rangle z\) 对交换的期望 \(b_i=\langle u_i,Su_i\rangle\) 等于 \(z\) 的物理位为 \(i\) 的概率，所以 \(b_i\ge0,\ b_0+b_1=1\)。将 \(u_i,U_i\) 投影到 \(\Pi_+,\Pi_-\) 后分别用 Cauchy 不等式，有
\[
 |\langle u_i,U_i\rangle|
 \le h(a_i,b_i)=
 \tfrac12\big[\sqrt{(1+a_i)(1+b_i)}+\sqrt{(1-a_i)(1-b_i)}\big].
\]
对齐 \(z\) 与 \(K\) 并用平方的凸性，得到 \(v\le\tfrac12\sum_i h(a_i,b_i)^2\)。取
\[
 g(b)=\max_{0\le a\le1}
 \{a^2+\gamma[1+ab+\sqrt{1-a^2}\sqrt{1-b^2}]\}.
\]
这里把负的 \(a\) 换成 \(|a|\) 只会增大上界。故 \(f\le g(b_0)+g(b_1)\)。

### 标量凹性

令 \(t>1\)。对实二维单位向量 \((a,\sqrt{1-a^2})\) 两个分量分别完成平方，得到
\[
 g(b)\le \gamma+t+\frac{\gamma^2}{4}
 \left(\frac{b^2}{t-1}+\frac{1-b^2}{t}\right).
\]
当 \(0<b\le1\) 时，取唯一使 \((\gamma b/[2(t-1)],\gamma\sqrt{1-b^2}/[2t])\) 为单位向量的 \(t\)，两项平方同时为零。等价地
\[
 b^2=\frac{(t-1)^2(4t^2-\gamma^2)}{\gamma^2(2t-1)},\qquad
 1<t\le1+\gamma/2.
\]
右边随 \(t\) 严格增加，因 \((t-1)^2/(2t-1)\) 和 \(4t^2-\gamma^2\) 都是严格递增的正数。\(b=0\) 由连续性取极限。对最优值求导（\(t\) 的偏导为零）有
\[
 g'(b)=\frac{\gamma^2 b}{2t(t-1)}>0,\qquad
 g'(b)^2=\gamma^2\frac{1-\gamma^2/(4t^2)}{2t-1}.
\]
后者严格下降，因为 \(\gamma^2(3t-1)<4t^3\) 在 \(t\ge1,\ 0<\gamma<1\) 成立。故 \(g\) 严格凹，\(f\le 2g(1/2)\)。

### 取等构造与数值区间

令 \(p=2,\ z=(|00\rangle+|11\rangle)/\sqrt 2\)，此时 \(b_i=1/2\)，两列各自的正、负投影在不同 \(i\) 之间都正交。取上述 \(t=t(1/2)\)、\(a=\gamma/[4(t-1)]\)，令
\[
 U_i=\sqrt{\frac{1+a}{6}}\,(I+S)u_i+
     \sqrt{\frac{1-a}{2}}\,(I-S)u_i .
\]
两列正交归一，所有上界取等，补全其余列即可。在 \(p\ge2\) 都可以嵌入，故任意维秩一的最大值为
\[
 f_1=2\left[\gamma+t+\frac{\gamma^2}{16}
       \left(\frac1{t-1}+\frac3t\right)\right].
\]
[精确验证器](src/rank1.py) 以有理区间隔离 \(s,\gamma,t\)，[日志](logs/rank1.log) 给出
\[
 5.1327100850394071840493<f_1<5.1327100850394071840494,\qquad
 s-f_1>0.06433 .
\]
因此任何反例的 \(X\) 至少为秩二。这个限制无需 \(m_0=0\)。

