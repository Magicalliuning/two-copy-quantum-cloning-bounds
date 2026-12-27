# 不同残余子空间可选不同控制轴

取 \(S=S_0\otimes I\)，在正 Takagi 支撑上设 \(X=x>0,\ \operatorname{Tr}x^2=1\)。记
\[
 \rho=x^2,\quad D=I_2\otimes x,\quad E=K^*K,\quad
 P=A^*\Pi_- A,\quad R=I-2P,\quad
 h=\tfrac12\|\sqrt D(P-JP)\sqrt D\|_F^2 .
\]
\(J\) 表示残余指标部分转置。允许 \(\rho\) 有重根。以下残余分解中的正交投影 \(F_j\) 可以为复数，彼此正交且和为 \(I\)。对残余矩阵记 \(\mathcal B(T)=\sum_j F_jTF_j\)，置 \(\rho_0=\mathcal B(\rho)\)、\(Y=I_2\otimes\sqrt{\rho_0}\)。

## 1. 分块判据

假定 \(R\) 保持各个 \(\mathbb C^2\otimes\operatorname{ran}F_j\)，并且在每个这样的空间内，可选一个测试位基使 \(R\) 的两个非对角测试块为零。允许每块有自己的测试轴。等价地，在 \(R\) 的 Pauli 展开中，四个残余系数都保持各块，且每块内的三个无迹方向系数张成的实空间维数至多为一。这里指三个 Pauli 系数矩阵本身，无须它们各自在残余位无迹。

令
\[
   L=\operatorname{Tr}(RYRY)-\operatorname{Tr}(RDRD),\qquad
   c_{\rm off}=\operatorname{Tr}E(\rho-\rho_0)
              =\operatorname{Tr}(E-\mathcal B(E))\rho .
\]
则
\[
 \boxed{\quad L\ge0,\qquad f+4h+L\le s+4\gamma c_{\rm off} .\quad}       \tag{1}
\]
因此当 \(4\gamma c_{\rm off}\le4h+L\) 时有 \(f\le s\)。此条件下，\(f=s\) 迫使 \(m_0=0\)，等号恰为[三维块正规形](DENSE_EQUALITY.md)。两个直接的充分条件如下。

* \(E\) 保持上述残余分解。此时 \(\rho\) 可以跨块混合。
* \(\rho\) 保持上述分解。此时 \(E\) 可以有跨块项。

任一条件都给 \(c_{\rm off}=0\)，因而 \(f\le s-4h-L\)。若整个输入上 \(R,E\) 具有同一分解，即使态有零方向，也可直接在原空间计算。对奇异 \(\rho\)，取满秩近似即得上界。等号分析在第 3 节给出。一般复对称态作 Takagi 变换时将整组投影一同按残余酉变换共轭，分块条件保持不变。

## 2. 用二次最小化证明 \(L\ge0\)

给定正定 \(Q\)，定义
\[
 m_t(Q)=\min_Z\left[
   \operatorname{Tr} (R-Z)^*Q(R-Z)+t^{-1}\operatorname{Tr}Z^*ZQ
                       \right],\qquad t>0 .
\]
在 \(Q\) 的本征基中，若 \(Q_{ii}=a_i\)，唯一最小点为
\[
       (Z_t)_{il}=\frac{ta_i}{ta_i+a_l}R_{il},\qquad
       m_t(Q)=\sum_{il}\frac{a_i a_l}{ta_i+a_l}|R_{il}|^2 .
\]
用变量代换 \(u=\sqrt{ta_i/a_l}\) 积分即得
\[
       \operatorname{Tr} R\sqrt Q R\sqrt Q
                  =\frac1\pi\int_0^\infty m_t(Q)\frac{dt}{\sqrt t}.
\]
取 \(Q=I_2\otimes\rho,\ Q_0=I_2\otimes\rho_0\)。因 \(R,Q_0\) 同时分块，\(Q_0\) 的最小点 \(Z_t^0\) 也保持各块。将这个最小点代入 \(Q\) 的代价时，仅用到 \(Q\) 的对角块，所得代价仍为 \(m_t(Q_0)\)。这就证明了积分后的 \(L\ge0\)。更具体地，设 \(Z_t\) 是 \(Q\) 的最小点，则
\[
 m_t(Q_0)-m_t(Q)=
 \|\sqrt Q(Z_t^0-Z_t)\|_F^2+t^{-1}\|(Z_t^0-Z_t)\sqrt Q\|_F^2 .
\]
这里的损失是确定的非负量。该论证到此为止只需 \(R\) 保持各块。

## 3. 各分块分别应用控制定理

在每块内，将 \(\sqrt{F_j\rho F_j}\) 在其正支撑上对角化。把对应的残余酉变换吸收到该块输入门，并在测试位和两个物理位同时选择该块的轴。这些变换只用于分别应用[控制定理](CONTROL_THEOREM.md)，不需要把不同物理转轴拼成同一个门。在这个测试基下，两个非对角测试块为零，故加权交换范数正是控制定理的对角量。每块按 \(\operatorname{Tr}(F_j\rho)\) 加权并求和，得到
\[
       \operatorname{Tr}(RYRY)+4\gamma\operatorname{Tr}(E\rho_0)\le s.
\]
原来基中的 \(\operatorname{Tr}(RDRD)=r+4h\) 由[部分转置亏量](CORRIDOR.md)的恒等式得到。相减即为 (1)。由于各块所用的是正矩阵的平方根，只涉及对角代理量，无需把原始 \(X\) 的各个对角块本身当作新态。

若 \(f=s\) 且 \(4\gamma c_{\rm off}\le4h+L\)，则每个有权重的控制定理都取等。[该定理第 6 节](CONTROL_THEOREM.md)的两个完美传输正交像与其余零传输空间表明，这一块上的 \(E\) 压缩是投影。若 \(0\preceq E\preceq I\) 的某个压缩为投影，压缩的每个 0 本征向量被 \(E\) 消灭，每个 1 本征向量被 \(I-E\) 消灭。因此所有这些支撑之间的交叉块也为零，\(E\) 压到 \(\operatorname{ran}\rho_0\) 后为投影。当 \(\rho\) 奇异时，\(\operatorname{ran}\rho\subseteq\operatorname{ran}\rho_0\)，因 \(\ker\rho_0\) 中的每个块分量都属于 \(\ker\rho\)。所以可在 \(\operatorname{ran}\rho_0\) 上应用[投影传输定理](PROJECTIVE.md)，推出 \(m_0=0\)。该定理允许态在这一空间上奇异。

## 4. 如何直接从两个投影找出各个轴

假设在所考察的输入空间上 \(P^2=P\)，而且 \(0\preceq JP\preceq I\)。后一条件是 \(P\) 与 \(I-P\) 都有正的部分转置。此时 \(JP\) 也为投影，因为 \(J\) 保持迹和 Hilbert–Schmidt 范数，\(JP-(JP)^2\) 为半正定、迹为零。

置
\[
    2P-I=I_2\otimes B+\sum_{\alpha=1}^3\sigma_\alpha\otimes H_\alpha,
             \qquad B=G-I .
\]
所有系数厄米。将 \((2P-I)^2=I\) 按 Pauli 基展开，有
\[
 B^2+\sum_\alpha H_\alpha^2=I,\qquad
 BH_\alpha+H_\alpha B+i[H_\beta,H_\gamma]=0
\]
其中 \((\alpha,\beta,\gamma)\) 循环排列。对 \(JP\) 写同一式，再将残余矩阵转置回来，交换子变号。因此
\[
       [H_\beta,H_\gamma]=0,\qquad BH_\alpha+H_\alpha B=0 .           \tag{2}
\]
反过来，若 \(P\) 是投影且三个 \(H_\alpha\) 两两可交换，则同样得到 (2)，也可推出 \(JP\) 是投影。

同时对角化三个 \(H_\alpha\)，将联合本征值向量 \(u\in\mathbb R^3\) 分组。把共线的非零 \(u\) 归为同一组，正负方向合并。零向量单独成组。由 (2)，\(B\) 将 \(u\) 的联合空间送入 \(-u\) 的联合空间，所以每组都被 \(B\) 保持。在非零组上，三个 \(H_\alpha\) 是同一厄米矩阵的三个实倍数，其共同轴就是该直线。零组上的测试轴任意。这给出第 1 节所需的 \(F_j\)。无需事先知道任意一个控制轴。

因而在双侧部分转置为正的投影情形，**只要 \(E\) 或 \(\rho\) 不混合上述不同轴组，就有 \(f\le s\)**。例如与所有 \(H_\alpha H_\beta\) 可交换足以保持这些组，因为这些乘积的联合本征值编码 \(uu^T\)。更一般地，若要严格超越，必有
\[
 \sum_{i\ne j}\operatorname{ReTr}(F_i E F_j\rho)
      >\frac{4h+L}{4\gamma}.
\]
特别地，\(E,\rho\) 在至少同一对不同组之间都要有非零项。对于不满足第 4 节投影假设的压缩，如果已直接识别出第 1 节的分解，仍可使用 (1)。

## 5. 无共同轴且传输非投影的例子

取[三维等号块](FRAMES.md)的三个直和，三块分别用 Pauli 的 \(X,Y,Z\) 轴，私有位标号完全分开。每块的高列为 \(z\mapsto z\otimes q_a\otimes e_a\)。同块两个 \(q_a\) 正交，互为对方的 \(t_a\)，低列将 \(t_a\) 送到 \(q_a\otimes t_a\otimes e_a\)。取 \(0<\theta<\pi/2\)，将整个物理输出左乘
\[
                         e^{i\theta S}=\cos\theta I+i\sin\theta S .
\]
因它与 \(S\) 可交换，\(R\) 不变。每块的两个测试分量分别交换低列与一条高列，另固定一条高列。它们不相同，各块所需控制轴不同。每块的残余矩阵仍为实对称，故在这些原始残余列上 \(JP=P\)。

新传输在每一高列给出
\((\cos\theta+i\sin\theta/2)q_a\otimes e_a\)，在本块的低列给出
\((i\sin\theta/2)\sum_a q_a\otimes e_a\)。因此两条高输入列之差是 \(E\) 的本征向量，本征值为 \(\cos^2\theta+\sin^2\theta/4\in(0,1)\)。各块私有输出正交，所以 \(E\) 保持三块。这些高列的传输 Pauli 期望也表明三个自旋压缩实线性独立。

现在取任意正定实对称态，允许跨三块的非零项，归一化后用实正交变换作 Takagi 对角化。此时 \(h=0\)，加权后各非零转轴系数依旧线性独立。故没有共同轴能令 \(r\le r_{\rm diag}\)，也没有方向能令三项传输自旋压缩的对应线性组合为零。但 (1) 仍给出 \(f<s\)。严格性来自 \(m_0=0\) 会迫使 \(E\) 在满活动支撑上为投影。

## 6. 物理测试和限制

[测试程序](src/axis_pinching.py)直接构造带私有标号、未分开私有输出、非投影压缩三组各 72 个等距门，另测三维等号块直和 24 例。它对照原门的 \(r,v\)，两种部分转置、Pauli 交换子、轴条件、每块的未归一化控制界，以及三个正参数的最小化恒等式。最大误差小于 \(1.75\cdot10^{-14}\)。三类随机门的 \(\rho-\rho_0\) 均非零。未分开私有输出时 \(c_{\rm off}\) 有正有负，不能凭分块条件直接舍去。见[完整日志](logs/axis_pinching.log)。

若无任何轴条件，\(f+4h\le s\) 本身为假。例如私有维数 1，取 \(A=I_4,\ x=I_2/\sqrt2\)，则 \(v=1,\ r=1,\ h=1/4\)，所以 \(f<s<f+4h=2+4\gamma\)。这也说明推导 (1) 时对 \(R\) 的条件确实有用。

~~~sh
./guard.sh python3 src/axis_pinching.py
~~~

### 高斯整数复核一个非投影实例

另取三个线性独立的实 Bloch 方向。对应的两个列向量用下列酉矩阵的两列指定。
\[
 I_2,\qquad
 \frac15\begin{pmatrix}3&-4\\4&3\end{pmatrix},\qquad
 \frac15\begin{pmatrix}3&4i\\4i&3\end{pmatrix}.
\]
在每块中按“高、高、低”排列残余列，按第 5 节构造 \(24\times18\) 等距门。取
\[
   \cos\theta+i\sin\theta=\frac{999999+2000i}{1000001},\qquad
   X_0=I_3\otimes\operatorname{diag}(130000,130000,50000)
                       +\mathbf1\mathbf1^T,\qquad
   X=X_0/\sqrt{108901860081},
\]
其中 \(\mathbf1\in\mathbb R^9\) 全为 1。此例的 \(X\) 正定，\(\rho\) 所有元素都非零。其从高列之差读到的 \(E\) 本征值为 \(999999000001/1000002000001\)。[高斯整数程序](src/axes_exact.py)直接核对 \(R^2=I,\ JR=R\)、\(E\) 分块、两组三方向独立性，并从原门算得
\[
 \begin{gathered}
      r=59801240054/36300620027,\qquad
      v=33800491218433836520018/36300692628276354620027,\\
      7295062\cdot10^{-12}\le m_0<7295063\cdot10^{-12},\\
      10235140\cdot10^{-12}<s-f<10235141\cdot10^{-12}.
 \end{gathered}
\]
这里可在原基计算 \(J\)，因 \(X\) 由实正交变换对角化。三组改坏的输入均被拒绝，见[记录](logs/axes_exact.log)。此例检验分块结论的适用性，得分未超越原式。

~~~sh
./guard.sh python3 src/axes_exact.py
~~~
