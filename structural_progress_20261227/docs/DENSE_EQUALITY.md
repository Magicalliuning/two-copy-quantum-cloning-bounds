# 任意稠密单门的等号结构与剩余问题

令 \(s=s_2,\ k=2/s,\ \gamma=4/(s-1)\)，故 \(s=1+k+4\gamma=2/k\)。物理交换 \(S=S_0\otimes I\)。矩阵 \(A\) 为任意 \(2m\) 阶酉矩阵，\(m=2d_{\rm priv}\)。记号沿用 [STRUCTURE.md](STRUCTURE.md) 第 1 节。令 \(X^T=X,\|X\|_F=1\)。以下允许复数。文中无假定 \(A\) 稀疏。

## 1. 零单失败定理

令 \(m_0=2(\|KX\|_F^2-\|KXK^T\|_F^2)\)。若 \(m_0=0\)，则 \(r+4\gamma v\le s\)。在此子类中，以下给出达到等号的**充要条件**，包括所有未使用维数的自由度。

做残余基变换 \(A\mapsto A(I_2\otimes U),\ X\mapsto U^*X\bar U\)，并任选私有基。等号对恰好有如下正规形。将残余空间分为 \(G\oplus L\oplus N\)，其中 \(G,L\) 的维数分别为 \(2h,h\)，\(h\ge1\)，\(d_{\rm priv}\ge2h\)。

* \(X=Y\oplus Z\oplus0\)，其中 \(Y=\mathrm{diag}(y_a)\) 与 \(Z\) 都是正对角矩阵。存在两两正交归一的私有向量 \(e_a\)，每个 \(a\) 配一个正交归一的单比特基 \(q_a,t_a\)。各 \(a\) 的基可以不同。
* 对任意单比特向量 \(z\)，有
  \[
  A(z\otimes|a\rangle)=z\otimes q_a\otimes e_a .
  \]
* 有单位向量 \(\ell_a\in L\) 使 \(t_a\otimes\ell_a\) 形成 \(\mathbb C^2\otimes L\) 的正交归一基，并有
  \[
  Z\bar\ell_a=k y_a\ell_a,\qquad
  A(t_a\otimes\ell_a)=q_a\otimes t_a\otimes e_a .
  \]
  在选定的正对角基中 \(\ell_a\) 必为实向量。未使用的输入 \(\mathbb C^2\otimes N\) 可以任意酉补全到输出正交补。

因此，非零奇异值按 \((\lambda,\lambda,k\lambda)\) 成组出现，允许不同组的 \(\lambda>0\) 不同。等号处必有
\[
 v=\frac{2}{2+k^2},\qquad r=\frac{2+4k}{2+k^2}.
\]
这些条件给出连续的酉门族。若 \(A,X\) 原本为实数，结论同样适用，所用的正规形变换允许进入复空间。

## 2. 分解和精确平方恒等式

先在 \(E=K^*K\) 的本征基中写 \(E=\mathrm{diag}(e_a)\)，\(0\le e_a\le1\)。有
\[
 m_0=\sum_{a,b}\big[e_a(1-e_b)+e_b(1-e_a)\big]|X_{ab}|^2 .
\]
括号为零当且仅当两者均为 0 或均为 1。由此 \(m_0=0\) 时，可在两个子空间分别作酉合同对角化，得到 \(X=Y\oplus Z\oplus0\)，其中 \(G=\mathrm{ran}(Y)\) 在 \(E=1\) 空间，\(L=\mathrm{ran}(Z)\) 在 \(E=0\) 空间。暂不假设维数关系。置 \(B=L\oplus N\)，把 \(Z\) 在 \(B\) 内补零。记 \(M_F=I_2\otimes F\)，且 \(J\) 只转置残余指标，不作共轭。对矩形块也沿用此记号。

把 \(RM_X\) 按 \(G,B\) 分块为
\[
 \begin{pmatrix} C & D\\ F & H\end{pmatrix},\qquad
 C=R_{GG}M_Y,\quad F=R_{BG}M_Y,\quad D=R_{GB}M_Z,\quad H=R_{BB}M_Z .
\]
这里 \(R=A^*SA\) 为厄米酉矩阵。直接按块求和给出
\[
\begin{aligned}
 r&=\langle RM_X,J(RM_X)\rangle_F=a+2\operatorname{Re}\langle D,JF\rangle_F+\langle H,JH\rangle_F,\qquad
 a=\langle C,JC\rangle_F,\\
 \|C\|^2+\|F\|^2&=2v,\qquad \|D\|^2+\|H\|^2=2(1-v).
\end{aligned}
\]
下文未标记的范数均为 Frobenius 范数。整理得到精确恒等式
\[
\begin{aligned}
 s-r-4\gamma v={}&(1-k)(v-a)+\tfrac k2\|C-JC\|^2
 + k^{-1}\|D-kJF\|^2\\
 &+(k^{-1}-1)\|H\|^2+\tfrac12\|H-JH\|^2. \tag{1}
\end{aligned}
\]

因为 \(E|_G=I\)，\(W=K|_G\) 等距。对 \(w\in G\)，两向量 \((\langle i|\otimes I)A_i w\) 的平均值的范数已达 \(\|w\|\)，而各自范数至多为 \(\|w\|\)。故二者都等于 \(Ww\)，并且 \(A_i w=|i\rangle Ww\)。写 \(W=\binom{W_0}{W_1}\) 为按第二物理比特分块的矩阵，则
\[
 (R_{GG})_{ij}=W_j^*W_i,\qquad Q=W Y W^T,\quad Q_{ij}=W_iY W_j^T .
\]
把 \(a\) 的四个迹循环移位可得
\[
 a=\sum_{ij}\langle Q_{ji},Q_{ij}\rangle_F,\qquad
 v-a=\tfrac12\sum_{ij}\|Q_{ij}-Q_{ji}\|^2. \tag{2}
\]
于是 (1) 全部非负。等号等价于
\[
 Q_{01}=Q_{10},\quad C=JC,\quad D=kJF,\quad H=0 . \tag{3}
\]
特别地 \(\|C\|^2=v,\ \|F\|^2=v,\ 2(1-v)=k^2 v\)，所以 \(G,L\) 均非空，且 \(v,r\) 已被唯一确定。

## 3. 从高空间的两个等号得到乘积向量

在 \(G\) 内，\(C=JC\) 意味着四个 \(W_j^* W_i Y\) 都是对称矩阵。取 \(i=j=0\)，令 \(B_0=W_0^*W_0\)。由 \(B_0Y=Y\bar B_0\) 及 \(Y>0\) 为对角阵知 \(B_0\) 是实对称矩阵且与 \(Y\) 可交换。事实上逐项取绝对值得到非零元只在相同的 \(y_a\) 组内，再代回得到实性。用每组内的实正交变换对角化 \(B_0\)。因 \(W_1^*W_1=I-B_0\)，此时
\[
 W_0|a\rangle=c_a u_a,\qquad W_1|a\rangle=d_a v_a,
 \qquad c_a,d_a\ge0,\quad c_a^2+d_a^2=1.
\]
各自非零的 \(u_a\) 及 \(v_a\) 构成两组正交归一向量。

令 \(I_*=\{a:c_a d_a>0\}\)。只在此集合中记 \(U_*=[u_a], V_*=[v_a]\)，\(D_*=\mathrm{diag}(y_a c_a d_a)\)。\(Q_{01}=Q_{10}\) 给出
\(U_* D_* V_*^T=V_* D_* U_*^T\)。若 \(I_*\) 非空，两侧列空间相同，故 \(V_*=U_*O\) 且 \(O\) 酉。于是
\[
 D_* O^T=O D_*,\qquad O D_*^2 O^*=D_*^2.
\]
第二式由第一式乘其伴随得到。因此 \(O\) 只混合同一 \(y_a c_a d_a\) 的下标，且逐组 \(O=O^T\)。再由 \(W_0^* W_1Y\) 对称，对每个 \(O_{ab}\ne0\) 有 \(c_a d_b y_b=c_b d_a y_a\)。结合 \(c_a d_a y_a=c_b d_b y_b\) 得 \(c_a=c_b,d_a=d_b,y_a=y_b\)。复对称酉矩阵的实、虚部为相互交换的实对称矩阵，故每组经实正交变换可同时对角化。这样 \(v_a=\exp(\mathrm i\theta_a)u_a\)。

集合 \(I_*\) 外，只有 \(c_a=1\) 或 \(d_a=1\) 两类。两类所用的私有向量都正交于上述公共空间，且由 \(W_0^* W_1Y\) 对称，它们彼此也正交。因此 \(W|a\rangle=q_a\otimes e_a\)，其中 \(e_a\) 两两正交归一。空的 \(I_*\) 同理。特别地 \(d_{\rm priv}\ge\dim G\)。

## 4. 低空间、重数与充分性

选单位向量 \(t_a\perp q_a\)。物理交换把 \(t_a\otimes q_a\otimes e_a\) 送到 \(q_a\otimes t_a\otimes e_a\)，后者正交于 \(A(\mathbb C^2\otimes G)\)。令
\[
 w_a=A^*(q_a\otimes t_a\otimes e_a)\in\mathbb C^2\otimes B,\qquad
 R_{BG}=\sum_a |w_a\rangle\langle t_a\otimes a|.
\]
\(w_a\) 正交归一。记 \(w_{ia}\) 为其第 \(i\) 个分量，\(t_{ia}\) 为 \(t_a\) 的对应坐标。展开 \(D=kJF\) 的第 \(i,j\) 块第 \(a\) 行有
\[
 t_{ia} w_{ja}^* Z = k y_a\overline{t_{ja}}\, w_{ia}^T .
\]
固定一个 \(t_{ja}\ne0\) 的 \(j\)，得到 \(w_{ia}=t_{ia}\ell_a\) 和 \(Z\bar\ell_a=k y_a\ell_a\)。所以 \(\ell_a\) 正好落在 \(Z\) 的 \(k y_a\) 本征空间，且在该正对角基中为实向量。

由 \(H=0\)，\(R\) 把 \(\mathbb C^2\otimes L\) 等距送入 \(\mathbb C^2\otimes G\)。又 \(R_{GB}=R_{BG}^*\) 的初始空间恰为 \(\mathrm{span}\{w_a\}\)。这证明 \(\mathbb C^2\otimes L=\mathrm{span}\{w_a\}\)。在 \(Z\) 的每个正本征空间内计维即得 \(y_a=\lambda\) 的重数为 \(Z\) 中 \(k\lambda\) 重数的两倍。

反过来，定理中的映射在给定两组输入上保持内积，且输出组之间相互正交。其任意正交补上的酉延拓都可用。它在 \(G\) 上有上述完美传输，在 \(L\) 上有
\[
 K|_L=\tfrac12\sum_a\langle t_a,q_a\rangle\, |t_a\otimes e_a\rangle\langle\ell_a|=0 .
\]
交换在这些向量上按构造给出 (3)，故 (1) 取等。这就完成必要性与充分性两向证明。

## 5. 与真实得分的关系

\(K|_L=0\) 消去低部分的所有端点收缩。完美传输部分的自由系数矩阵为 \(Q=W Y W^T\)。按两个未测试物理位、Alice 私有位、Bob 私有位的共同顺序，四个收缩分别使用 \(Q_{ij}\) 或 \(Q_{ji}\)。由 (2) 的取等条件，四个 \(F_{if}\) 相同。在端点平方公式中取 \(y=2 L_0^{-1}F\) 即得到分数 \((4+s)/16\) 的列向量。列算子的最大奇异值给物理得分的下界。对任意补全，并不由这个列向量单独推出整个博弈算子的上界。

