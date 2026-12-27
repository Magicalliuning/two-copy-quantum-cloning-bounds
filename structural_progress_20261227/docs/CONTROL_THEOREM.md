# 任意轴的对角交换不等式与测试位控制分支的精确解

假设 \(S=S_0\otimes I\)，无私有符号。使用 [统一记号](STRUCTURE.md)，\(s\) 是 \(t^3-2t^2-17t+2=0\) 在 \((5,6)\) 的根，\(\gamma=4/(s-1)\)，\(k=2/s\)。取复对称态的 Takagi 基，在支撑上 \(x=\operatorname{diag}(x_j)>0,\ \operatorname{Tr}x^2=1\)。\(A\) 限制在活动列上是等距映射。

## 1. 定理和具体覆盖范围

任选一个单比特基，同时用于测试位和两个物理输出位。定义
\[
   r_{\rm diag}=\sum_{i=0,1}\|\sqrt x\,R_{ii}\sqrt x\|_F^2 .
\]
**对每个基、任意复门、任意有限秩，都有**
\[
             \boxed{r_{\rm diag}+4\gamma v\le s .}                   \tag{1}
\]
因此，只要有一个基满足 \(r\le r_{\rm diag}\)，就有原目标 \(f\le s\)。在该条件下 \(f=s\) 必须 \(m_0=0\)。其取等态按 [稠密正规形](DENSE_EQUALITY.md) 和 [独立三维块](FRAMES.md) 分类。特别地，若在活动支撑上 \(R_{01}=0\)，则 \(r\le r_{\rm diag}\) 自动成立，允许任意稠密门与正的 \(m_0\)。本节将 [此前的 5.19881059 上界](PHYSICAL_DUAL.md) 降至精确的 \(s\)。标准立方根三维块可达。

还可以直接测量是否满足这一条件。将 \(\sqrt{I\otimes x}\,R\,\sqrt{I\otimes x}\) 写为
\[
  I\otimes T_0+\sum_{i=1}^3 \sigma_i\otimes T_i
\]
其中 \(\sigma_i\) 是 Pauli 矩阵，\(T_i\) 厄米。设 \(G_{ij}=\operatorname{ReTr} T_i^*T_j,\ 1\le i,j\le3\)。在单位轴 \(n\) 下，
\(r_{\rm diag}=2\|T_0\|^2+2n^TG n\)。又因混合项只对残余坐标转置，
\[
 r=2\sum_{i=0}^3\big(\|T_i\|^2-2\|\operatorname{Im}T_i\|^2\big).
\]
因此条件等价于
\[
          \operatorname{Tr}G-\lambda_{\max}(G)
                \ \le\ 2\sum_{i=0}^3\|\operatorname{Im} T_i\|^2 .       \tag{2}
\]
本节对 (1) 无额外条件。将 (1) 应用于 \(r\) 时需要 (2) 或其他足以比较这两个量的假设，不能自动涵盖所有轴混合。

## 2. 三种输出和两组 Gram 矩阵

以下从门本身推导，不要求 \(R_{01}=0\)。把 \(A\) 的矩阵块按两个物理位和测试位写为 \(A_{uv,i}\)，各块的列标号为残余方向。这里不预乘 \(\sqrt x\)。令 \(\bar i=1-i\)，得到两组三个矩阵
\[
 Z_{i,0}=\binom{A_{ii,i}}{A_{\bar i\bar i,i}},\quad
 Z_{i,1}=\binom{A_{\bar i i,\bar i}}{0},\quad
 Z_{i,2}=\binom{A_{i\bar i,\bar i}}{0}.
\]
对每个 \(i\)，把 \(Z_{i,0},Z_{\bar i,1},Z_{\bar i,2}\) 纵向叠合的矩阵 \(B_i\) 满足 \(B_i^*B_i=I\)。在九维实坐标中取基 \(e_{ab}\)，\(a,b=0,1,2\)，以及
\[
 \begin{gathered}
 D=e_{00},\quad P=e_{11},\quad N=e_{22},\quad T=e_{01}+e_{10},\quad J=e_{12}+e_{21},\\
 t=D+P+N,\quad t_-=D-P-N,\quad h=D+P+T,\quad d=e_{20}+e_{21}.
 \end{gathered}
\]
\(F\) 交换 \(a,b\)，\(W=\operatorname{diag}(1,-1,-1)\otimes I_3\)。定义
\[
 Y_{i,ab}=Z_{i,a}^*Z_{i,b},\qquad
 Y_\sigma=(Y_0+\sigma Y_1)/\sqrt2,\quad \sigma=\pm1 .
\]
用 \(Y_i(v)\) 记按向量 \(v\) 线性组合。等距性给出 \(Y_+(t)=\sqrt2 I,\ Y_-(t_-)=0\)。

令 \(y^\sigma_{jl}\in\mathbb C^9\) 为 \(Y_\sigma\) 的各个 \(jl\) 矩阵元组成的向量，\(M^\sigma_{jl}=\operatorname{Re}(\bar y^\sigma_{jl}(y^\sigma_{jl})^T)\)。这是实、虚部外积之和，且 \(M^\sigma_{lj}=F M^\sigma_{jl}F\)。定义
\[
 U_\sigma=\sum_{jl}x_jx_l M^\sigma_{jl},\quad
 H_\sigma=\sum_{jl}x_l^2 M^\sigma_{jl}.
\]
写 \(U=U_+, V=U_-\)。由于 \(R_{ii}=Y_i(D)+Y_{\bar i}(J)\)，
\[
 \begin{aligned}
  t^T U t&=2,\\
  r_{\rm diag}+4\gamma v+\gamma\sum_i\|A_{\bar i\bar i,i}x\|^2
     &=(D+J)^T U(D+J)+(D-J)^T V(D-J)+\gamma\,t^T U h .              \tag{3}
 \end{aligned}
\]
最后一项来自 \(Z_{i,0}+Z_{i,1}\) 的平方，附加行的额外费用已列在等式左侧。

## 3. 五项非负量

令 \(\rho\) 是把 \(t^T U\) 排成的 \(3\times3\) 矩阵。第一项使用
\[
               B=I_3\otimes \rho-H_+-W H_- W\succeq0.                \tag{4}
\]
为核对，给定输出行标号 \(a\)，令 \(\eta(i,a)=i\) 当 \(a=0\)，其余为 \(\bar i\)。在 \(B_i\) 的第 \(a\) 层放入 \(Z_{\eta(i,a),b}|l\rangle\)，其他层补零，得向量 \(v^{il}_{ab}\)。将 \(x_l(I-B_i B_i^*)v^{il}_{ab}\) 对 \(i,l\) 直和，取实 Gram 矩阵。单位投影部分给出 \(I_3\otimes\rho\)，被减去的部分给出 \(H_++WH_-W\)。

另四项使用两个频率 \(\nu=0,\omega\)，其中
\[
             L_0=\log(s/2),\qquad \omega=\frac{\pi}{2 L_0}.
\]
令 \(\theta_{jl}=\log(x_l/x_j)\)，
\[
 U_\sigma(\nu)=\sum_{jl} x_jx_l e^{i\nu\theta_{jl}}M^\sigma_{jl},
 \qquad \mathcal R(A)_{ac,bd}=A_{ab,cd}.
\]
有复厄米正矩阵
\[
 P(\nu)=\mathcal R(U_+(\nu)+U_-(\nu)),\qquad
 Q(\nu)=\mathcal R(U_+(\nu)-U_-(\nu)).                               \tag{5}
\]
具体地，取 \(z_j=x_j e^{-i\nu\log x_j}\)。对同一组 \(i=i'\) 或两组 \(i\ne i'\)，构造 \(G^{ii'}_{ac}=Z_{i,a}\operatorname{diag}(z) Z_{i',c}^*\)。把 \(\operatorname{Tr}(G^{ii'}_{bd})^*G^{ii'}_{ac}\) 作为 \(ac,bd\) 元，分别对同组或异组求和，再与将所有 \(Z\) 逐项共轭而保持 \(z\) 不变的结果平均，得到 (5)。这是 Gram 矩阵的转置，仍为正半定。相位次序是 \(z_j\bar z_l\)。不带相位时即为第 2 节的重排。

## 4. 物理乘子与一元矩阵

[七张实矩阵](checks/control_kernel.json) 的每个元素存为三个有理数字符串 \((u,v,w)\)，表示 \(u+vs+ws^2\)。读出 \(L,P_0,Q_0,P_1^{\rm r},P_1^{\rm i},Q_1^{\rm r},Q_1^{\rm i}\) 并把最后四个组合成复矩阵 \(P_1,Q_1\)。它们满足
\[
 L\succ0,\qquad P_0,Q_0,P_1,Q_1\succeq0 .
\]
下标 0、1 对应 (5) 的两个频率。令 \(\ell=\operatorname{vec}(\operatorname{Tr}_1 L)\)，此处取迹的是 \(3\times3\) 外层块。设
\[
\begin{aligned}
 A_+&=L,\quad A_-=WLW,\qquad u_\sigma=D+\sigma J,\\
 E_\sigma&=-u_\sigma u_\sigma^T-\mathcal R(P_0+\sigma Q_0)
    +\mathbf1_{\sigma=+}\left[\tfrac{s}{2}tt^T-
                \tfrac12(tz^T+zt^T)\right],\quad z=\gamma h+\ell,\\
 Y_\sigma^{(c)}+iY_\sigma^{(s)}&=-\mathcal R(P_1+\sigma Q_1),\\
 K_\sigma(\theta)&=E_\sigma+
       (e^\theta A_\sigma+e^{-\theta}F A_\sigma F)/2+
       \cos(\omega\theta)Y_\sigma^{(c)}+\sin(\omega\theta)Y_\sigma^{(s)} .
\end{aligned}
\]
\(K_\sigma(\theta)\) 是实对称矩阵，\(K_\sigma(-\theta)=F K_\sigma(\theta)F\)。下列是零浮点检查的核心断言。

* 在对称坐标 \(F=+I\) 上，\(K_+(0)\) 半正定，核为 \(\operatorname{span}(h,N)\)。
* 在 \(F=+I\) 与 \(t_-^\perp\) 的交上，\(K_-(0)\) 半正定，核为 \(\operatorname{span}(h)\)。
* 对所有 \(\theta\ge0\)，\(K_+(\theta)\) 在 \(t^\perp\)、\(K_-(\theta)\) 在 \(t_-^\perp\) 上半正定。两个限制矩阵均只在 \(0,L_0\) 处有核。在 0 处的核分别由 \(h-2N,h\) 张成，在 \(L_0\) 处均由 \(d\) 张成。

将 \(s\) 减去 (3) 右侧，所得数恰好等于
\[
 \langle L,B\rangle+
 \sum_{\nu=0,\omega}\big(\langle P_{\nu}',P(\nu)\rangle+
                          \langle Q_{\nu}',Q(\nu)\rangle\big)
     +\sum_{\sigma,j,l}x_jx_l\langle K_\sigma(\theta_{jl}),M^\sigma_{jl}\rangle . \tag{6}
\]
这里 \(P'_0=P_0,\ P'_\omega=P_1\)，\(Q'\) 同理，内积取 \(\operatorname{ReTr} A^*B\)。展开时 \(e^\theta\) 项给出 \(x_l^2\)，而 \(e^{-\theta}\) 项交换 \(j,l\) 后给出同样的和。在相位部分，实、虚部分别与余弦、正弦配对。

前五项由 (4)、(5) 非负。对 \(j\ne l\)，\(y^\sigma_{jl}\) 落在相应正交补内。对 \(j=l\)，实部在对称坐标，虚部在反对称坐标，后者自动垂直于 \(t,t_-\)。分别应用上述三条断言即可证明每项均非负，得到 (1)。


## 5. 怎样验证连续区间

[标准库整数核验程序](src/exact_control_kernel.py) 独立读取七张矩阵。它不调用数值优化器，没有特征值容差。[完整日志](logs/exact_control_kernel.log) 中，两个符号共有 1,593 个正定 Bernstein 系数矩阵和 8 个尾部角点，另有 4 次篡改拒绝。

### 5.1 精确的零点、主子矩阵和实性

有理三元组在 \(\mathbb Q[s]\) 内依 \(s^3=2s^2+17s-2\) 运算。核向量、导数所乘的代数系数逐项验零。四个正半定乘子的复核向量依次是 \(h+kN,N,h+ikN,N\)。将复矩阵实化为 \(\left(\begin{smallmatrix}\Re&-\Im\\ \Im&\Re\end{smallmatrix}\right)\)，删除核向量在非零坐标上的行列后验证正定。核方向与保留的坐标互补，所以该检验充分。对角约束同样在实对称基上检查核与互补主子矩阵。各次正定检验以整数二分隔离根至 \(10^{-96}\)，将待检三次域矩阵向下取整到 \(10^{-42}\) 的网格，每项区间宽度至多三个网格单位，再在对角线多减去矩阵阶数的四倍个网格单位。这样由行和估计可得严格下界，最后用整数顺序主子式检验。

把 \(z=\theta/L_0\) 作为自变量。对 \(z=0,1\) 处相应的核向量 \(v\)，程序同时检查 \(v^T (dK/dz)v=0\)。例如 \(z=1\) 时分别验证 \(d^T Y_\sigma^{(c)}d=0\) 和
\(d^T[(s/2)A_\sigma-k F A_\sigma F]d=0\)。这两式使导数中乘 \(\pi/2\) 和 \(L_0\) 的系数各自消失，无需把超越数当作代数数。

### 5.2 有界区间

在 \(0\le z\le14\) 中按最近整数 \(j\) 分段，令 \(y=z-j,\ |y|\le1/2\)。先限制到相应八维正交补。当 \(j=0\) 或 1 时，取已知核向量为首基向量，并将该行和列各除以 \(y\)。第 5.1 节的恒等式保证能用 Taylor 展开连续补上 \(y=0\)。当 \(y\ne0\) 时这是可逆合同。

每段所需函数均为常数、\((s/2)^j e^{L_0 y},\, k^j e^{-L_0 y}\) 或正余弦。中心相位为 \(j\pi/2\)，故正余弦系数只需换位和变号。程序取次数 26 的 Taylor 多项式。若一个元素除过 \(y^r,\ 0\le r\le 2\)，它的第 \(n\) 项取原第 \(n+r\) 项。用有向取整的整数区间运算包住 \(L_0=2\operatorname{atanh}((s-2)/(s+2))\) 和 \(\pi/2=8\arctan(1/5)-2\arctan(1/239)\)。各取 80 项，尾项用自变量绝对值不超过 \(1/2\) 的几何级数控制。每个系数的区间宽度小于 \(10^{-28}\)。

程序逐元素检查各中心的五个前因子绝对值之和不超过 \(10^8\)。指数或角频率绝对值小于 2。由指数级数在 \(|y|\le1/2\) 的余项界，除去 \(y^r\) 后每元素余项不超过 \(3\cdot 2^r\,10^8/27!\)。将 \(y=\pm u/2\) 代入后，8 倍的余项与舍入误差总和小于 \(10^{-15}\)，因此每个矩阵多减 \(10^{-15}I\) 仍足以验证原函数。

若 \(P(u)=\sum_{m=0}^{26} C_m u^m\)，在 \(0\le u\le1\) 的第 \(i\) 个 Bernstein 矩阵为
\[
               \sum_{m=0}^i \frac{\binom{i}{m}}{\binom{26}{m}} C_m .
\]
基函数非负且和为 1，故每个矩阵正定即可。程序使用公分母，必要时在中点用整数 de Casteljau 细分。两个符号分别有 30、29 个叶区间，最大细分深度均为 1。去掉首行首列的缩放后，这同时确认先前列出的零点和精确核维数。

### 5.3 无界尾部

当 \(z\ge14\)，正向指数项只会增加，反向指数项正半定。程序在相应正交补上验证
\[
        E_\sigma+(s/2)^{14} A_\sigma/2
                    \ \pm Y_\sigma^{(c)}\ \pm Y_\sigma^{(s)}\succ0
\]
的四种符号。由凸性即得所有允许相位的严格正性。

## 6. 取等时的门与态

先假定 (1) 取等。式 (3) 中的附加费用必须为零，即 \(A_{\bar i\bar i,i}=0\)。式 (6) 中每个 \(j=l\) 的实部向量都在第 4 节所列的对称核中，虚部所在的反对称空间无核。因 \(D+P-T\) 与 \(h,N\) 均正交，两个正矩阵
\[
             Y_i(D+P-T)=(Z_{i,0}-Z_{i,1})^*(Z_{i,0}-Z_{i,1})
\]
的对角元全为零，故 \(Z_{i,0}=Z_{i,1}\)。

现在可使用 [MATCHED.md](MATCHED.md) 式 (1) 的推导，其中第一步直接用 \(r_{\rm diag}\) 即为等式，不需要任何交叉块假设。用该文的 \(D_0,D_1,N\) 表示三个残余正矩阵。它们的像 \(G_0,G_1,G_*\) 两两正交，\(x=D_0+D_1+N\) 保持这些空间，且 \(C_i C_i^*=k T_i T_i^*\)。所以 \(C_i\) 与 \(T_i\) 在私有输出上有同一像 \(E_i\)。门在 \(G_i\) 上把 \(|j\rangle G_i\) 送到 \(|j,i\rangle E_i\)，在 \(G_*\) 上把 \(|\bar i\rangle G_*\) 送到 \(|i,\bar i\rangle E_i\)。两个测试位输入正交，对比同一物理位置 \(|0,1\rangle\) 的两个像，得到 \(E_0\perp E_1\)。由上述像的分布，交换保持每个活动测试分支，故 \(R_{01}=0\)。

若再有 \(r\le r_{\rm diag}\) 且 \(f=s\)，则 \(r=r_{\rm diag}\)，[MATCHED.md](MATCHED.md) 第 2 节的实性证明适用，得到 \(m_0=0\)。于是可用完整的 [等号正规形](DENSE_EQUALITY.md)。在本节的条件内，等号的各活动块可全部采用同一轴对。任意补全不改变单态的该项得分。反方向由共同轴的标准三维块直接验证。

## 7. 独立检查和方法边界

[控制模型](src/control_phase.py) 的有限抽样只用于提出候选。[精确提升](src/export_control_kernel.py) 在三次域内处理了 89 条线性关系，其中 62 条独立。[最终检查器](src/exact_control_kernel.py) 直接读原始物理乘子，不需要重做搜索。

[独立收缩程序](src/control_audit.py) 用真实门构造所有矩阵，包括 (4) 的投影余项和 (5) 的四个完整复 Gram 矩阵。初次对拍时它在一条复相位路径中用反了 \(z_j\bar z_l\) 的次序，[诊断日志](logs/control_audit_diag.log) 记录该错误。改正后，128 个随机实复门和 8 个立方根直和样本的 [最大恒等式误差](logs/control_audit.log) 为 \(5.33\cdot10^{-15}\)。其中 89 个随机门在抽检所用的固定轴上 \(r>r_{\rm diag}\)，所以需要明确区分一般形式 (1) 与原目标 \(f\)。这 89 个样本未逐个优化轴，不据此推断其是否满足 (2)。

