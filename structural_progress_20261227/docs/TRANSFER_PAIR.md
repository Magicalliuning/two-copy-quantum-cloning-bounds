# 将受控定理移到一般门的传输矩阵

这一节给出另一个任意秩的严格判据。它不需要交换压缩在测试位上能够对角化，允许 \(m_0>0\)。记号 \(D,T,P,B,F,\Phi\) 与 [秩约化](RANK_REDUCTION.md) 一致，其中 \(F\) 是根保真度；\(J\) 是残余位部分转置。令
\[
 \Theta(C)=I_2\otimes\operatorname{Tr}_1 C-C,\quad
 \mathfrak t(C)=(Y\otimes I)\bar C(Y^*\otimes I),\qquad
 Y=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
\]
于是 \(\Phi(C)=C+2\Theta(C)\)，对厄米 \(C\) 有 \(\Theta(C)=\mathfrak t(JC)\)。

## 1. 一个两矩阵不等式

对任意正对角 \(y,\ \operatorname{Tr}y^2=1\)，任意两个正收缩 \(P_i\) 和正半定 \(C_i\)（阶数均与 \(y\) 相同），有
\[
\begin{aligned}
 \sum_{i=0,1}\bigg[&
  \|\sqrt y(I-2P_i)\sqrt y\|_F^2\\
  &+4\gamma\{F(yP_i y,C_i)+F(y(I-P_i)y,C_i+2C_{\bar i})
                         -2\operatorname{Tr} C_i\}\bigg]\le s .       \tag{1}
\end{aligned}
\]
证明沿用 [控制定理](CONTROL_THEOREM.md) 的三行等距映射。先取 \(Z_0,Z_1\) 使 \(Z_{\bar i}^*Z_{\bar i}=2C_i\)。在第 \(i\) 个等距映射中把三行记为 \(T_i,M_i,N_i\)，令 \(L_i^\pm=(M_i\pm N_i)/\sqrt2\)。选取
\[
 (L_i^-)^*L_i^-=P_i,\qquad
 \binom{T_i}{L_i^+}^*\binom{T_i}{L_i^+}=I-P_i .
\]
这两块可以任意独立选左奇异基。对应的交换压缩对角块为 \(I-2P_i\)。传输部分的两行是 \(K_i=(T_i+M_{\bar i})/2\)。这些矩阵总能嵌入物理门，给 \(T_i,M_{\bar i},N_{\bar i}\) 同一个私有子空间，两个 \(i\) 用正交子空间。两测试分支的像于是正交，补全任意。

平方配方给出
\[
 \sum_i\|K_i y\|^2\ge
 \sum_i\bigg[
 \left\langle\binom{T_i}{L_i^+}y,\binom{Z_i}{Z_{\bar i}/\sqrt2}\right\rangle+
 \left\langle L_i^-y,Z_{\bar i}/\sqrt2\right\rangle
 -\|Z_i\|^2\bigg].
\]
两项内积的最大值由极分解给出，恰好是 (1) 中两项根保真度。私有空间维数允许取足够大，故能同时达到这两个最大值。(1) 由控制定理的对角代理量上界推出。

## 2. 从两矩阵不等式回到原门

令 \(\mathcal U\) 为一个酉或反酉共轭，保持 \(D=I_2\otimes x\) 且 \(\mathcal U^2(C)=C\)。恒等和 \(\mathfrak t\) 都允许。定义
\[
  \Delta_{\mathcal U}(P,C)=
      F(T-B,\Phi(C))-F(T-B,C+2\mathcal U(C)),\qquad
  h=\tfrac12\|\sqrt D(P-JP)\sqrt D\|_F^2 .
\]
在 (1) 中取 \(y=D/\sqrt2,\ (P_0,P_1)=(P,\mathcal U(P)),\
(C_0,C_1)=(C,\mathcal U(C))/2\)。因根保真度对共同酉、反酉共轭不变且同时缩放一次齐次，得到
\[
  r+4h+4\gamma\{F(B,C)+F(T-B,C+2\mathcal U(C))-2\operatorname{Tr}C\}\le s .
\]
这里使用 \(\|\sqrt D(I-2P)\sqrt D\|^2=r+4h\)，可直接比较 [两个亏量](CORRIDOR.md)。

给定实际门，令 \(Z=Kx=\binom{Z_0}{Z_1},\ C=[Z_1,-Z_0]^*[Z_1,-Z_0]/2\)。[秩约化的平方配方](RANK_REDUCTION.md) 对这个具体 \(C\) 给出传输量上界。合并后有
\[
  \boxed{\quad f\le s-4h+4\gamma\Delta_{\mathcal U}(P,C).\quad}         \tag{2}
\]
压缩问题中也能选用达到 (1) 式保真度变分最大值的 \(C\)，此时 (2) 对固定 \(x,P\) 的最佳门有效。

**推论。** 以下任何一个条件都给出 \(f\le s\)。

* \(JC=C\)，此时取 \(\mathcal U=\mathfrak t\)。
* \(C\) 在某个测试位基下分块对角，此时取交换两个对角块的测试位酉共轭。
* 更一般地，\(\Theta(C)=\mathcal U(C)\)，或只要求 \(\gamma\Delta_{\mathcal U}(P,C)\le h\)。

前两种情形都给出更强的 \(f\le s-4h\)。判据只针对传输矩阵的指定压缩。一般 \(C\) 的 \(\Theta(C)\) 甚至可能不是正半定，故不能假定所需的 \(\mathcal U\) 总存在。若要严格违例，对于所有允许的 \(\mathcal U\) 都必须有 \(\gamma\Delta_{\mathcal U}>h\)。

[数值交叉检查](src/transfer_check.py) 验证了 168 个门，其中 48 例额外显式构造辅助三行等距映射。[日志](logs/transfer_check.log) 最大残差 \(8.72\cdot10^{-10}\)。在 84 个随机门中有 12 个未满足 \(\mathcal U=\mathfrak t\) 的充分判据，所以此判据本身不能替代一般情形的证明。

