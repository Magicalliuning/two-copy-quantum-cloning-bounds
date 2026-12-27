# 对任意稠密门的必要条件

本节针对 \(S=S_0\otimes I\)，不要求 \(m_0=0\)。它使用单态、三重态两个正交投影和 \(2\times2\) 分块的部分转置。所有归一化、\(P,D,T,B,\Phi,J\) 同 [RANK_REDUCTION.md](RANK_REDUCTION.md)。可先删掉 Takagi 对角阵 \(x\) 的零元。\(P\) 在整个输入上是投影，限制在支撑上通常只是正收缩。

## 1. 结论

记 \(\varepsilon=\max(0,-\lambda_{\min}(JP))\)，称 \(\varepsilon=0\) 为 PPT。若 \(f=r+4\gamma v\ge s\)，必要条件为

\[
 \boxed{\,s-4\gamma\le r<1.9776,\quad
  \frac{s-1.9776}{4\gamma}<v<1-(4/81)^2\,}.                       \tag{A}
\]
第一式的左界由 \(v\le1\) 给出。在 PPT 情形进一步有
\[
 \boxed{1.47<r<1.928.}                                                  \tag{B}
\]
以下任一情形都排除达到或超过边界。

* \(\|[P,D]\|_F\le1/20\) 且 \(\varepsilon\le1/250\)，此时 \(s-f>0.0006\)。
* \(P\) 为 PPT 且与 \(D\) 交换，此时 \(s-f>0.015\)。特别地，若非零奇异值全相等且在此支撑上的 \(P\) 为 PPT，这个结论成立。不可去掉此条中的 PPT 前提直接引用该证明。

更一般的定量式见下文 (5)。等号构造的三项奇异值并不全相等。若在其未使用维度上外加恒等补块，整个 \(P\) 可以有非正的部分转置。删掉零奇异值后取压缩可消除这种无关影响。

## 2. 两个亏量和一个对偶余项

记 \(\mathfrak t(M)=(Y\otimes I)\bar M(Y^*\otimes I)\)，其中 \(Y=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)。在厄米矩阵上，它与 \(J\) 交换，且
\[
 \mathfrak t(JP)=I_2\otimes\operatorname{Tr}_1P-P,\qquad
 \Phi(P)=P+2\mathfrak t(JP).
\]
设
\[
 z=\operatorname{Tr}(T P)-\operatorname{Tr}(BP)
   =\operatorname{Tr}T(P-P^2)+\tfrac12\|[P,D]\|^2,\qquad
 h=\tfrac12\|D^{1/2}(P-JP)D^{1/2}\|^2 .
\]
范数没有下标时为 Frobenius 范数。由 \(J\) 的自伴等距性，及 \(D=I_2\otimes x\) 中 \(x\) 为实对角阵，有
\[
 d=(2-r)/4=z+h,\quad 0\le d\le1.                                     \tag{1}
\]
上界也由 \(|r|\le\|RD\|^2\le2\) 得到。

将本门的传输矩阵按第二物理位分成 \(K_0,K_1\) 两块，置
\[
 H=\tfrac12[K_1,-K_0]^*[K_1,-K_0],\qquad C=DHD,\quad
 N=D^{1/2}H D^{1/2}.
\]
因 \(K\) 为压缩，\(\|[K_1,-K_0]\|_{\rm op}\le\sqrt2\)，故 \(0\le H\le I\)，且 \(\operatorname{Tr}C=v/2\)。另有 \(\|N\|^2=\operatorname{Tr}DHDH\le\operatorname{Tr}D^2 H^2\le v/2\)。

取 \(1<a<4/3,\ c=4-3a,\ b=a-c,\ w=1/c-1/a\)。在 [压缩对偶](SIGNED_LIFT.md) 的平方配方中使用真实门的 \(Z=Kx\)，在两个符号空间分别用 \(U_0=cI+bP,\ V=aI-bP\)。这次保留未抵消的余项。由 \(U_0+\Phi(V)-4I=-2b\mathfrak t(JP)\) 得
\[
 v\le v_0+b\sigma,\qquad
 v_0=\tfrac12\{\operatorname{Tr}B(cI+bP)^{-1}
     +\operatorname{Tr}(T-B)(aI-bP)^{-1}\},\qquad
 \sigma=-\operatorname{Tr}C\,\mathfrak t(JP).                         \tag{2}
\]
这里 \(0\le B\le T\)。对两个逆函数在 \([0,1]\) 上取端点割线，有
\[
 v_0\le (1-z)/a+z/c=1/a+w z .
\]
若 \(P^2=P\)，割线为等式。由定义，\(\sigma\le\varepsilon v/2\)，在 PPT 时可将其整个舍去。

## 3. 无任何正部分转置假设时的估计

对任意 \(M\ge0\)，有 \(\langle M,JM\rangle\ge-\|M\|^2/2\)。为证明，写 \(m=\operatorname{Tr}_1M\)，则
\[
 \langle M,JM\rangle=u-t,\qquad
 u=\operatorname{Tr}(m\bar m),\quad t=\operatorname{Tr}M\mathfrak t(M).
\]
因为 \(0\le M\le2 I_2\otimes m\)，所以 \(t\le 2u\)，另一方面 \(t\le\|M\|^2\)。这里的块不等式可对 \(M=\sum_j v_jv_j^*\) 逐项由二项 Cauchy 不等式证明。两式合并即得结论。因此
\(\|(I-J)M/2\|^2\le3\|M\|^2/4\)。

由于 \(C,\mathfrak t(P)\ge0\)，有
\[
\begin{aligned}
 \sigma&\le\operatorname{Tr}C\mathfrak t(P-JP)
     =\langle (I-J)N/2,\,\mathfrak t(D^{1/2}(P-JP)D^{1/2})\rangle\\
 &\le\sqrt{3 v h/4}.
\end{aligned}
\]
这一步用到了 \(J\) 的负本征空间及 \(\mathfrak t(D)=D\)。将 \(z=d-h\) 代入 (2)，对 \(\sqrt h\) 完成平方，
\[
 v\le1/a+w d-w h+b\sqrt{3vh/4}
 \quad\Longrightarrow\quad
 (1-3abc/16)v\le1/a+w d.                                            \tag{3}
\]
取 \(a=1.294\)。右界代入 \(f=2-4d+4\gamma v\) 后是 \(d\) 的仿射函数。在 \([0,0.0056]\) 的两端都严格小于 \(s-0.00058\)。故 \(r\ge1.9776\) 不可能达到 \(s\)。当 \(r=2\) 时直接令 \(a\uparrow4/3\)，此时 \(z=h=0\)，得到 \(v\le3/4\)。

在 PPT 时直接用 \(v\le 1/a+w d\)。在 \(0\le d\le0.018\) 取 \(a=1.235\)，在 \(0.1325\le d\le1\) 取 \(a=1.09\)。分别给出 \(s-f>0.005,\ s-f>0.001\)。这证明 (B)。

## 4. 接近完美传输

令 \(A'\) 为门在活动列上的等距映射，\(L=I_2\otimes K\)，\(R=(A')^*S A'\)，\(R_0=L^* S L\)。有 \(\|(A'-L)D\|^2=2(1-v)\)，且 \(\|L\|_{\rm op}\le1\)。由 [高空间平方式](DENSE_EQUALITY.md) 第 2 节式 (2) 的相同指标展开（迹循环不需要等距性），有
\[
 r_0=\langle R_0D,J(R_0D)\rangle\le\|KxK^T\|^2\le v .
\]
另有
\[
 r-r_0=\operatorname{Re}\operatorname{Tr}
        (R-R_0)D J(R+R_0)D,\qquad
 R-R_0=(A'-L)^* S A'+L^* S(A'-L).
\]
两个迹分别将误差因子和邻接的 \(D\) 放在一起。因 \(R,R_0\) 为厄米压缩，\(\|(JR)D\|=\|D R\|\le\sqrt2\)，同理适用于 \(R_0\)。Cauchy 不等式给出 \(|r-r_0|\le8\sqrt{1-v}\)。于是若 \(t=\sqrt{1-v}\le4/81\)，
\[
  f\le(1+4\gamma)(1-t^2)+8t<s-0.001 .                              \tag{4}
\]
第二个不等号只需查递增性和右端点。这证明 (A)。

## 5. 小交换子与非投影压缩

这里在 (2) 中保留逆矩阵，不使用割线。设 \(g_a(t)=t/(c+bt)+(1-t)/(a-bt)\)。在 \(P\) 的本征基中，将下标 \(i,j\) 和 \(j,i\) 的两项平均。对 \(p=\lambda_i(P),q=\lambda_j(P)\)，有
\[
\begin{aligned}
&\tfrac12\left(\frac{p}{c+bq}+\frac{1-p}{a-bq}
             +\frac{q}{c+bp}+\frac{1-q}{a-bp}\right)
 -\tfrac12(g_a(p)+g_a(q))\\
&=\tfrac b2(p-q)^2
 \left(\frac1{(c+bp)(c+bq)}+\frac1{(a-bp)(a-bq)}\right).
\end{aligned}
\]
括号对各变量分别凸，故不超过 \(1/c^2+1/a^2\)。乘上 \(|D_{ij}|^2/2\) 求和得到 \(v_0\) 与 \(\operatorname{Tr}Tg_a(P)/2\) 的比较。

取 \(a=6/5\)，设 \(y=t(1-t)\)。此时 \(g_a(t)=(c+2by)/(ac+b^2y)\)，对全部 \(0\le t\le1\) 有
\[
 2-8y+4\gamma g_a(t)<s-0.015 .
\]
清除分母后是首项系数为正且判别式为负的二次式。结合 (1)、(2)、\(\operatorname{Tr} T=2\) 与 \(\sigma\le\varepsilon v/2\)，得
\[
 \boxed{\displaystyle
 f<s-0.015+3.3\|[P,D]\|^2-4h+1.6\gamma\varepsilon .}                  \tag{5}
\]
实际的交换子系数为 \(\gamma b(1/c^2+1/a^2)-2<3.295\)。这就给出第 1 节的直接判别条件。

[零浮点常数检验](src/exact_corridor.py) 的 [日志](logs/exact_corridor.log) 包含两次改坏参数后被拒绝的测试。另有 [矩阵抽检](src/corridor_checks.py) 的 [输出](logs/corridor_checks.log)，360 个样本中有 296 个非 PPT，恒等式最大误差 \(7.77\times10^{-16}\)。上面的证明不以抽检为前提。
