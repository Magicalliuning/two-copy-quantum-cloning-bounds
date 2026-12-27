# 一般门的正交补全与定量排除

[投影传输定理](PROJECTIVE.md)要求三个 Pauli 交叉块为零。本节用附加私有输出精确消去交叉块，并保留变化量，得到允许非零交叉块的排除条件。只用 \(S=S_0\otimes I\)。

先取正 Takagi 支撑，写 \(X=x>0,\operatorname{Tr}x^2=1\)。沿用 \(A=I\otimes K+\sum_{j=1}^3\sigma_j\otimes L_j,\ E=K^*K,\ G=\operatorname{Tr}_{\rm test}(A^*\Pi_- A)\)。记
\[
 \Delta_j=K^*L_j,\qquad q^2=\sum_{j=1}^3\|\sqrt x\,\Delta_j\sqrt x\|_F^2,\qquad \eta=1/6 .
\]
结论是
\[
 \begin{aligned}
 f+\eta m_0&\le s+79q+177q^2, &&\text{任意门和态},\\
 f+\eta m_0&\le s+39.81q+174q^2, &&\text{若 }f\ge s .
 \end{aligned}                                                       \tag{1}
\]
因此，若 \(m_0>0\) 且 \(q\le m_0/240\)，则 **\(f<s\)**。若 \(m_0=0\)，用[等号分类](DENSE_EQUALITY.md)。第二行的附加假设用于反证，不能直接把这一行作为任意态上的估计。

## 1. 构造一个与原输出正交的辅助部分

对每个 \(j\) 任选 \(B_j,D_j\) 使 \(B_j^*D_j=\Delta_j\)。定义
\[
 C=\sum_j B_j^*B_j,\qquad D=\sum_j D_j^*D_j,\qquad H=2(C+D).
\]
所有 \(j\) 各用两份互相正交的新增私有空间。在 \(j,a,b\) 为 \(1,2,3\) 的循环排列时，向门中追加以下两组行。
\[
       I\otimes B_j-\sigma_j\otimes D_j,\qquad
       \sigma_a\otimes B_j-i\sigma_b\otimes D_j .                    \tag{2}
\]
每组行中的附加输出向量 \(z\) 都先嵌入
\(\frac1{\sqrt2}(|0\rangle|0\rangle+|1\rangle|1\rangle)\otimes z\)，第一位是第二物理比特，后一位及 \(z\) 为私有位。不同组使用不同私有标号，故物理交换不在组间产生交叉项。

记叠合原门与附加行后的矩阵为 \(T\)。由 \(\sigma_a\sigma_b=i\sigma_j\)，(2) 两组在列 Gram 中的无迹项分别是 \(-\sigma_j\otimes(\Delta_j+\Delta_j^*)\) 和其相反数。Bell 嵌入使交换在新增输出上的压缩为 \(I/2\)。于是
\[
 \begin{split}
 T^*T&=I_2\otimes(I+H),\qquad
 T^*ST=R+\tfrac12 I_2\otimes H,\qquad R=A^*SA,\\
 K_T^* K_T&=E+C,\qquad K_T^* L_{T,j}=\Delta_j-B_j^*D_j=0 .
 \end{split}                                                       \tag{3}
\]
令 \(J=\sqrt{I+H}\)，\(A'=T(I_2\otimes J^{-1})\)，\(X'=JxJ^T\)。新门等距，仍满足三个交叉块为零。因此投影传输定理对这个**未归一化**的新态给出
\(r'+4\gamma v'+\eta m_0'\le s\|X'\|_F^2\)。

## 2. 得分的精确变化

用实对称双线性形式
\([M,N]_x=\operatorname{Tr}M x\bar N x\) 作用在厄米矩阵上。若二者均半正定，结果非负。将 \(J\) 和 \(J^{-1}\) 在收缩中抵消，并用 \(R_{00}+R_{11}=2(I-G)\)，得到
\[
 \begin{aligned}
 \|X'\|^2&=[I+H,I+H]_x,\\
 r'&=r+2[I-G,H]_x+\tfrac12[H,H]_x,\\
 v'&=[E+C,I+H]_x,\qquad
 m_0'=2[E+C,I+H-E-C]_x .
 \end{aligned}                                                     \tag{4}
\]
故对**任意**上述分解有
\[
\begin{aligned}
 f+\eta m_0\le s
 &+[N_1,C]_x+[N_2,D]_x\\
 &+(4s-2-8\gamma-2\eta)[C,C]_x
    +(8s-4-8\gamma-4\eta)[C,D]_x+(4s-2)[D,D]_x,                    \tag{5}\\
 N_1&=(4(s-1)-4\gamma-2\eta)I+4G-8\gamma E,\\
 N_2&=4(s-1)I+4G-(8\gamma+4\eta)E .
\end{aligned}
\]
这条矩阵估计保留了具体门上的 \(G,E\)，可直接使用。以下对它作统一估计。

## 3. 选取平衡的分解

写 \(\sqrt{x}\Delta_j\sqrt{x}=U_j\Sigma_j V_j^*\) 为奇异值分解，取 \(\lambda>0\)。
\[
 B_j=\sqrt{\lambda\Sigma_j}\ U_j^*x^{-1/2},\qquad
 D_j=\sqrt{\Sigma_j/\lambda}\ V_j^*x^{-1/2}.
\]
记 \(n(M)=\|\sqrt x M\sqrt x\|_F\)。由三角不等式和 Cauchy 不等式，
\[
    n(C)\le\lambda\sqrt3\,q,\qquad n(D)\le\sqrt3\,q/\lambda,\qquad
    |[M,N]_x|\le n(M)n(N).
\]
两矩阵 \(N_i\) 都正半定。先用 \(0\le G\le2I\) 与 \(E\ge0\)，取 \(\lambda=1\)，得到 (1) 的第一行。

## 4. 门接近边界时的更强常数

在[投影传输定理第二节](PROJECTIVE.md)的等距编码 \(\mathcal C\) 中，令 \(P_1,P_2\) 分别是第 0、1 位与第 1、2 位的单态投影。则 \(E=\mathcal C^*P_1\mathcal C,\ G=2\mathcal C^*P_2\mathcal C\)。两种配对各有两个标准等距列，其交叉 Gram 为 \(-I_2/2\)，故 \(P_1P_2P_1=P_1/4\) 及反向等式成立。

设 \(Z=8P_2-cP_1,\ c>0\)。在两投影像的和上，
\(Z^2=(8-c)Z+6cI\)，可先分别右乘 \(P_1,P_2\) 验证。正交补上右端为 \(6cI\)。因此 \(T=4G-cE\) 满足
\[
        T^2\preceq \mathcal C^*Z^2\mathcal C\preceq(8-c)T+6cI.
\]
对 \(N=aI+T\)，若 \(2a+8-c>0\)，就有
\[
 n(N)^2\le\operatorname{Tr}x^2N^2\le
 a^2+(2a+8-c)(4t-cv)+6c,\qquad t=\operatorname{Tr}Gx^2 .
\]
第一步按对称下标平均，用 \(2x_i x_j\le x_i^2+x_j^2\)。

当 \(f\ge s\)，[偏迹矩界](MOMENTS.md)给 \(t<0.65954068\)，[相位界](PHASE_BOUND.md)给 \(v>0.88677,\ m_0<0.17608\)。代入 \(N_1,N_2\) 对应的两个 \(a,c\)，有 \(n(N_1)<9.989216,\ n(N_2)<13.216597\)。取 \(\lambda=23/20\) 得线性系数小于 39.81，二次系数小于 174。最后，
\[
                39.81/240+174\cdot0.17608/240^2<1/6 .
\]
所以 \(0<m_0\) 时，\(q\le m_0/240\) 与 \(f\ge s\) 不相容。

## 5. 复验

[常数检查器](src/completion_support.py)以三次根有理隔离和整数平方根向外估计，见[日志](logs/completion_support_final.log)。其中对每个 \(N_i\)，向上取 \(a\)、向下取 \(c\) 先得到一个更大的正半定矩阵，再用上式。半正定序下 \(n\) 单调，这避免了直接猜测关于 \(c\) 的单调方向。

[物理测试](src/completion_check.py)将 80 个具有非投影 \(E\) 且三个交叉块为零的等距门扩成投影传输，最大误差小于 \(3.30\cdot10^{-11}\)。对另 128 个任意门，分别取 \(1,23/20\) 作 (2) 至 (5) 的物理核对，256 次的最大归一化误差小于 \(1.09\cdot10^{-14}\)。见[两组记录](logs/completion_check_final.log)。

~~~sh
./guard.sh python3 src/completion_support.py
./guard.sh python3 src/completion_check.py
~~~


## 6. 只补偿交叉块的厄米部分

用[投影定理的第二份系数](PROJECTIVE.md)取 \(\eta=89/500\)。另记
\[
 u^2=\sum_j\left\|\sqrt{x}\,\frac{\Delta_j+\Delta_j^*}{2}\sqrt{x}\right\|_F^2\le q^2 .
\]
由厄米和反厄米部分在实 Frobenius 内积下的正交性得最后一步。本节证明，对 \(f\ge s\) 的门必有
\[
 \boxed{\displaystyle
 \tfrac{89}{500}m_0\le
 16.74q+22.84u+28.25q^2+84.09qu+56.37u^2 .}                    \tag{6}
\]
因此任意严格违例必有 \(q>m_0/224\)。下表的每一行在 \(m_0>0,\ u\le zq\) 下都给出排除条件。

| \(z\) | 足以推出 \(f<s\) 的条件 |
|---:|---|
| 0 | \(q\le m_0/95\) |
| \(1/4\) | \(q\le m_0/127\) |
| \(1/2\) | \(q\le m_0/159\) |
| \(3/4\) | \(q\le m_0/191\) |
| 1 | \(q\le m_0/224\) |

保留式 (2) 第一组行，取 \(\lambda=27/20\)。第二组改用
\(\sigma_a\otimes F_j-i\sigma_b\otimes H_j\)，使
\(F_j^*H_j=(\Delta_j+\Delta_j^*)/2\)，构造同第 3 节，比例取 1。因第二组只须抵消 \(\Delta_j+\Delta_j^*\)，列 Gram 的无迹项仍正好抵消。记
\[
  D'=\sum_j(D_j^*D_j+F_j^*F_j+H_j^*H_j),\qquad H=C+D' .
\]
式 (3)、(4) 继续成立，且 \(n(C)\le\sqrt3\lambda q,\ n(D')\le\sqrt3(q/\lambda+2u)\)。

令 \(d=4\gamma+2\eta,\ N=2(s-1)I+2G-dE,\ N_C=N-dI+4\eta E\)。在式 (4) 中展开 \(C,D'\)，得
\[
 \begin{aligned}
 f+\eta m_0-s\le{}&
     [N_C,C]_x+[N,D']_x+(s-\tfrac12-4\gamma)[C,C]_x\\
 &+(2s-1-d)[C,D']_x+(s-\tfrac12)[D',D']_x .
 \end{aligned}
\]
所有二次项系数为正，且 \(N,N_C\succeq0\)，后一个矩阵的标量下界为 \(2(s-1)-8\gamma=2k>0\)。对 \(2N_C,2N\) 应用第 4 节的两个投影估计，依次取
\((a,c)=(4(s-1)-2d,8\gamma-4\eta)\) 和 \((4(s-1),8\gamma+4\eta)\)。于是 \(n(N_C)<3.538702062,\ n(N)<6.592189956\)。代入 \(n(C),n(D')\) 的上界并逐项向上取整，得到 (6)。若 \(q\le m_0/n\)，右侧除以 \(m_0\)，再取 \(m_0<0.17608\)，即得各行的严格结论。

[有理常数程序](src/refined_constants.py)与[输出](logs/refined_constants.log)逐项给出向外取整值和五个分母。[物理测试](src/refined_completion.py)直接构造附加行，覆盖 128 个一般门、128 个交叉块为反厄米的门。[日志](logs/refined_completion.log)中最大归一化误差小于 \(8.36\cdot10^{-15}\)。反厄米组 \(q\) 达到 0.473 以上，说明该测试包含非零的交叉块。

~~~sh
./guard.sh python3 src/refined_constants.py
./guard.sh python3 src/refined_completion.py
~~~
