# 可共同对角化的测试位与传输振幅相同时的严格界

> [控制定理](CONTROL_THEOREM.md)消除了上界所需的振幅匹配假设，并在取等时推出匹配。本文给出后续取等分析所用的平方恒等式。

这里 \(S=S_0\otimes I,\ s=s_2,\ k=2/s\)，\(x\) 为正 Takagi 对角阵，\(f\) 按 [统一记号](STRUCTURE.md) 定义。只需在活动列上作以下假设。采用 [PHYSICAL_DUAL.md 第 3 节](PHYSICAL_DUAL.md) 的矩阵。

**定理。** 在某个共同单比特基下，假定 \(R_{01}=R_{10}=0\)，且
\[
             B_i=0,\qquad T_i=P_{\bar i}\quad(i=0,1).
\]
即接收测试位的两路有效传输振幅逐项相同。则任意维的复门均有 \(f\le s\)，等号必有 \(m_0=0\)，从而适用 [零单失败等号分类](DENSE_EQUALITY.md)。可先任意选择复 Takagi 基，假设并不要求 \(m_0\) 消失。若把 \(B_i\) 附加到 \(T_i\) 下，这两个条件也等价于 \(Y_i(D+P-T)=0\)。

## 1. 定量亏量

令 \(C_i=N_{\bar i}\)，定义
\[
 D_i=T_i^*T_i,\quad N=C_0^*C_0=C_1^*C_1,\quad
 J_i=T_i^*C_i+C_i^*T_i .
\]
\(N\) 的两个表达式相等是因为两个测试分支的归一化均给出
\(x=D_0+D_1+N\)。有
\[
 \sqrt x R_{ii}\sqrt x=D_i+J_{\bar i},\qquad
 \sqrt x K^*K\sqrt x=D_0+D_1 .
\]
写 \(a_i=\|D_i\|_F,\ n=\|N\|_F,\ d=\operatorname{Tr}(D_0 D_1),\
t_i=\operatorname{Tr}(D_i N)\)，均非负。令 \(h=\operatorname{Tr}x^2\)，则
\[
\begin{aligned}
 hr&\le\sum_i\|D_i+J_{\bar i}\|_F^2,\qquad
 hv=\langle x,D_0+D_1\rangle,\\
 \|J_i\|_F^2
 &=2\operatorname{Tr}(T_i T_i^* C_i C_i^*)
       +2\operatorname{ReTr}(C_iT_i^*)^2
 \le 2a_i n+2t_i,\\
 2\langle D_{\bar i},J_i\rangle
 &\le4\|T_i\sqrt{D_{\bar i}}\|_F\|C_i\sqrt{D_{\bar i}}\|_F
 =4\sqrt{d\,t_{\bar i}} .
\end{aligned}
\]
第二行右界来自 Frobenius 内积的不等式和
\(\|C_i T_i^*\|^2=t_i\)。第一行用厄米矩阵 \(M=D_i+J_{\bar i}\) 的
\(\operatorname{ReTr}(M\bar M)\le\|M\|^2\)，取等当且仅当 \(M\) 实。

用 \(s=1+k+4\gamma=2/k\) 展开，
\[
\begin{aligned}
 h(s-f)\ \ge{}&
 k\sum_i(a_i-n/k)^2+2(1+k)d+(s+k-1)(t_0+t_1)
               -4\sqrt d(\sqrt{t_0}+\sqrt{t_1}).                         \tag{1}
\end{aligned}
\]
由 \(\sqrt{t_0}+\sqrt{t_1}\le\sqrt{2(t_0+t_1)}\)，末三项非负且只在
\(d=t_0=t_1=0\) 时为零，因为 \(2(1+k)(s+k-1)>8\)。事实上 \(5<s<6\) 已足以给出严格不等式。

## 2. 取等时的实性

若 \(f=s\)，则 \(a_0=a_1=n/k>0\)。从 \(d=t_0=t_1=0\) 和矩阵正性可知
\(D_0,D_1,N\) 的像空间两两正交。Frobenius 内积取等给出
\(C_i C_i^*=k T_i T_i^*\)。于是 \(T_i^*C_i\) 从 \(N\) 的像映到 \(D_i\) 的像，且
\[
        J_i^2=k D_i^2+N^2/k,\qquad D_i J_{\bar i}=J_{\bar i}D_i=0.
\]
又 \(M_i=D_i+J_{\bar i}\) 都实，故
\[
 M_0^2+M_1^2=(1+k)x^2+(2/k-1-k)N^2 .
\]
最后一个系数为 \(4\gamma>0\)。这强制 \(N^2\) 实，故其正平方根 \(N\) 也实。在活动空间上 \(E=K^*K\) 的压缩为
\(x^{-1/2}(x-N)x^{-1/2}\)，正好是与 \(x\) 可交换的实正交投影。因而
\(\|KxK^T\|^2=\|Kx\|^2\)，即 \(m_0=0\)。标准三维立方根块达到此界。

这里的振幅匹配条件比 \(R_{01}=0\) 多。只保留后者时可用 [5.19881059 的严格上界](PHYSICAL_DUAL.md)，上面的 \(D_i=P_{\bar i}^*P_{\bar i}\) 则未必成立。

