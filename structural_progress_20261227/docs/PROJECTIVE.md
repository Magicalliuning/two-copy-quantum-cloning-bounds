# 投影传输定理与正单失败质量的严格亏量

**第 7 节给出最终的 \(f+0.17805\,m_0\le s\)，并证明其全部等号满足 \(m_0=0\)。** 下文先用 \(1/6\) 介绍矩阵恒等式和验证方法，再提高系数。

令 \(s=s_2,\ \gamma=4/(s-1),\ S=S_0\otimes I\)。在任意有限维上取复等距门
\(A:\mathbb C^2\otimes\mathcal H\to\mathbb C^2\otimes\mathbb C^2\otimes\mathcal P\)，
\(X^T=X,\ \|X\|_F=1\)。第一输出比特与输入测试比特取相同基。记 \(\sigma_0=I\)，\(\sigma_1,\sigma_2,\sigma_3\) 为标准 Pauli 矩阵。写
\[
 A=I_2\otimes K+\sum_{j=1}^3 \sigma_j\otimes L_j,\qquad
 K=\tfrac12\operatorname{Tr}_{\rm test\to first}A,\qquad E=K^*K .
\]
\(K,L_j\) 均从残余空间映往第二物理比特与私有位。记 \(m_0=2(\|KX\|^2-\|KXK^T\|^2)\)。这里和下文未写下标的矩阵范数均为 Frobenius 范数。

**定理。** 在整个残余空间上或在 \(X\) 的活动支撑上，只要下列任意一条成立，就有
\[
                       \boxed{\displaystyle f+\tfrac16 m_0\le s .}       \tag{1}
\]

* \(E\) 是正交投影。
* \(K^*L_j=0\) 对 \(j=1,2,3\) 都成立。误差项之间无须正交。

第二条覆盖第一条。限制到某个支撑时，先把 \(A\) 限制到相应的输入列，再按定义重算 \(E\) 和三个交叉矩阵。即使全空间的投影压缩到支撑后不再是投影，第二条仍会保留。

**等号与博弈。** 在此范围内，\(f=s\) 必有 \(m_0=0\)，故 \(f=s\) 的充要形式由[零单失败分类](DENSE_EQUALITY.md)给出，活动部分是奇异值 \((\lambda,\lambda,2\lambda/s)\) 的三维块直和。第 5 节将系数提高至 \(89/500\)，从而也分类了 (1) 的等号。若两方的门分别在整个输入上满足第二条，响应为 \(A,SA,SB,B\)，则[直和及取差支定理](BRANCHES.md)适用，完整物理得分 \(W\le w_2\)。两方门及其私有维数可以不同。

## 1. 交叉项为零与投影扩维

由等距性有 \(E+\sum_j L_j^*L_j=I\)。若 \(E\) 是投影，\(A\) 在其像上的作用恰为 \(I\otimes K\)，在核上与这部分输出正交。因此 \(K^*L_j=0\)。反之，对方形酉门，由 \(AA^*=I\) 得
\[
           \sum_j K^*L_jL_j^*K=K^*(I-KK^*)K=E-E^2 .
\]
故方形酉门上的两条全空间条件等价。对等距门该和只保证至多为 \(E-E^2\)。

设 \(K^*L_j=0\)。令 \(M=A-I\otimes K\)。有
\[
   (I\otimes K)^*M=0,\qquad M^*M=I_2\otimes(I-E).
\]
在 \(\mathcal H_H=\operatorname{ran}E\) 上将 \(K\) 极分解为 \(W\sqrt E\)，在 \(\mathcal H_L=\operatorname{ran}(I-E)\) 上将 \(M\) 极分解为 \(V(I\otimes\sqrt{I-E})\)。两极因子在相应支撑上等距，\(V\) 的测试位至第一输出位的偏迹为零。定义
\[
 \widetilde A=[I_2\otimes W,\ V],\qquad
 J=\binom{\sqrt E}{\sqrt{I-E}},\qquad
 \widetilde X=JXJ^T .
\]
这里按高低残余空间作直和，\(\widetilde A\) 的两组输出正交。它的传输矩阵是 \([W,0]\)，故传输压缩是投影。\(J\) 等距，\(A=\widetilde A(I_2\otimes J)\)。把这两式代入算分式有 \(\|\widetilde X\|=\|X\|,\ \widetilde r=r,\ \widetilde v=v,\ \widetilde m_0=m_0\)。因此只需证明投影情形，其中允许 \(\widetilde X\) 奇异。

## 2. 投影传输带来的物理恒等式

以下在传输为投影的空间中证明 (1)。作 Takagi 变换令 \(X=x\ge0\) 为实对角，**保留所有零方向**。使用[物理 Gram 记号](PHYSICAL_DUAL.md)和[输出投影](OUTPUT_PROJECTION.md)的 \(C_{tu}=(-1)^t A_{u,1-t}\)，\(u\) 为两个输出比特。把八块按行叠成
\[
 \mathcal C=2^{-1/2}\sum_a |a\rangle C_a,\qquad
 \Pi=|\psi^-\rangle\langle\psi^-|_{01}\otimes I_2,\qquad
 |\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt2 .
\]
省略私有位的恒等矩阵。由等距性，
\(\mathcal C^*\mathcal C=I,\ \mathcal C^*\Pi\mathcal C=E\)，
且 \(\mathcal C^*(T\otimes I_4)\mathcal C=0\) 对任意无迹的测试矩阵 \(T\) 成立。因为 \(E\) 是投影，
\[
      (\Pi\mathcal C-\mathcal C E)^*(\Pi\mathcal C-\mathcal C E)=E-E^2=0.
\]
写 \(\Pi_H=\Pi,\Pi_L=I-\Pi\)。从 \(\Pi_H\mathcal C=\mathcal C E\) 及其低空间版本立刻得到
\[
       \mathcal C^*\Pi_i(T\otimes I_4)\Pi_j\mathcal C=0
                     \quad(i,j\in\{H,L\}).                           \tag{2}
\]
取 \(T=|0\rangle\langle1|,|1\rangle\langle0|,\operatorname{diag}(1,-1)\)，用实向量化的式 (2) 系数张成 \(\mathcal Z\)。高高项恒零，其余九个系数向量线性独立。置
\[
 \mathcal N_+=\mathcal Z^\perp,\qquad
 \mathcal N_-=\mathcal N_+\cap p^\perp,\qquad
 p=\tfrac12\operatorname{vec}I_8 .
\]
两者维数为 \(55,54\)。令 \(E_{ab}=C_a^*C_b\)，\(u_{ab}^+,u_{ab}^-\) 分别为其实、虚部，
\[
 (A_\sigma)_{ab,cd}=\langle\sqrt x u^\sigma_{ab}\sqrt x,\sqrt x u^\sigma_{cd}\sqrt x\rangle,\qquad
 (B^\sigma)_{ab,cd}=\langle u^\sigma_{ab}x,u^\sigma_{cd}x\rangle .
\]
则 \(A_\sigma,B^\sigma\) 的像都在 \(\mathcal N_\sigma\)。式 (2) 同时保证 \(\mathcal N_\sigma\) 在指标翻转 \(F(ab)=ba\) 下不变。

**另一条关键恒等式**对 \(B=B^++B^-\) 成立。令 \(P_H=\Pi\otimes I_8\) 作用于二重下标的首个标号。则
\[
                              P_H B (I-P_H)=0.                      \tag{3}
\]
事实上，先把 \(E_{ab}\) 在首个标号上乘 \(\Pi\)，得到的是 \(E E_{ab}\)，因为 \(\Pi\mathcal C=\mathcal C E\) 且 \(\Pi\) 实对称。低空间相应给 \((I-E)E_{ab}\)。两组右乘 \(x\) 后仍在 Frobenius 内积下正交，取实部即 (3)。只须用 (3) 对两种符号之和成立，不要求 \(E\) 在当前 Takagi 基为实。

## 3. 精确矩阵不等式

置 \(H=A_++A_-\)，\(Q=A_+-A_-\)。沿用[输出投影证明](OUTPUT_PROJECTION.md)中的重排 \(\mathcal R\)、\(V_{ij},b,\rho\)。这里 \(b=2\operatorname{vec}\Pi\)。其中的四个事实对零奇异值仍成立，因为全部表达式只用乘法和平方根。
\[
\begin{gathered}
 \mathcal R(H),\mathcal R(Q)\succeq0,\qquad
 I_4\otimes\rho-\operatorname{Tr}_t B\succeq0,\qquad
 B^\sigma\mp A_\sigma F\succeq0,\\
 p^THp=1,\quad p^THb=4v,\quad
 r=\sum_{ij} V_{ij}^T Q V_{ji},\quad m_0=2v-b^TQb/8.
\end{gathered}
\]
这里 \(A_\sigma F=FA_\sigma\)，\(A_\sigma\succeq0\)。取 \(\eta=1/6\) 并令
\[
 C=(\gamma+\eta/2)(pb^T+bp^T)/2,\quad
 D=\sum_{ij}V_{ij}V_{ji}^T-\eta bb^T/8 .
\]
于是 \(\langle C,H\rangle+\langle D,Q\rangle=f+\eta m_0\)。

从[三次域系数表](checks/split_k_1_6.json)取三个实正半定矩阵 \(P,Q',L\)，阶数依次为 \(64,64,32\)，另取三个实对称矩阵 \(X_0,U_+,U_-\)，与原态 \(X\) 无关。记
\[
   Y=I_2\otimes L+X_0,\qquad
   \ell=\operatorname{vec}(\operatorname{Tr}_4 L),\qquad
   \mathcal S(M)=(M+M^T+FMF+FM^TF)/4 .
\]
所用的精确检验如下。
\[
\begin{aligned}
 &P_H X_0P_H=(I-P_H)X_0(I-P_H)=0,\\
 &Y\pm U_\sigma\succeq0 \quad\text{在 }\mathcal N_\sigma\text{ 上},\\
 &K_\sigma=\mathcal S\!\left(spp^T-C-\sigma D-\mathcal R(P+\sigma Q')
                -(p\ell^T+\ell p^T)/2+U_\sigma F\right)
     \succeq0 \quad\text{在 }\mathcal N_\sigma\text{ 上}.
\end{aligned}                                                       \tag{4}
\]
由 (3) 得 \(\langle X_0,B\rangle=0\)。展开下式右侧，用该等式消去交叉项，得到
\[
\begin{aligned}
 s-f-\eta m_0={}&\langle P,\mathcal R(H)\rangle+
   \langle Q',\mathcal R(Q)\rangle+
   \langle L,I_4\otimes\rho-\operatorname{Tr}_t B\rangle\\
 &+\tfrac12\sum_{\sigma,\tau=\pm1}
     \langle Y+\tau U_\sigma,B^\sigma-\tau A_\sigma F\rangle
   +\sum_{\sigma=\pm1}\langle K_\sigma,A_\sigma\rangle .
\end{aligned}                                                       \tag{5}
\]
最末项的对称化不影响内积。倒数第二项只需在对应 \(\mathcal N_\sigma\) 上半正定，因为另一矩阵的像在其中。故右侧逐项非负，(1) 得证。

## 4. 证书与独立核验

[检验器](src/exact_split.py)按原始 8 个物理标号构造全部约束，以有理消元求核基，按 (4) 直接限制。未假定待测门具有旋转对称性。[算术内核](src/split_field.py)使用 \(s^3=2s^2+17s-2,\ 4\gamma=s^2-s-18\)。系数表中的每个矩阵有三层整数，分别对应 \(1,s,s^2\)，同除以 den。U 的每层先列正号再列负号。分母位长 279。以下是[实际验算](logs/exact_split_k_1_6.log)的秩。

| 矩阵 | 阶数 | 秩 | 核维数 |
|---|---:|---:|---:|
| \(P,Q'\) 各 | 64 | 40 | 24 |
| \(L\) | 32 | 14 | 18 |
| \(Y+U_+,Y-U_+\) | 55 | 22, 18 | 33, 37 |
| \(K_+\) | 55 | 15 | 40 |
| \(Y+U_-,Y-U_-\) | 54 | 22, 23 | 32, 31 |
| \(K_-\) | 54 | 22 | 32 |

消元按精确非零模式拆成互相正交的连通块。每步用当前主元 \(d\) 做 \(d A_{ij}-A_{ri}A_{rj}\)，再除以上次非零主元。除法由乘法矩阵的伴随与行列式实现，每个整数余数都必须为零。正主元的符号用 \((5,6)\) 内三次根的二进有理隔离判定。遇到零主元时整条剩余行均须严格为零。因这些变换给出正倍数的 Schur 补，核维数和半正定性都被精确验证。另含两个不定例和五项篡改，分别改坏外部矩阵、交叉约束、输出矩阵、目标系数和总分母。

[物理收缩复核](src/split_audit.py)直接从实际门的八行块重建式 (2) 至 (5)，包括随机正交或酉旋转的高低传输门和三维块。共 120 例，其中 66 例 \(m_0>10^{-7}\)，最大 \(m_0=0.61112\ldots\)。[日志](logs/split_audit_k_1_6.log)中恒等式及逐对展开误差均小于 \(6.84\cdot10^{-15}\)。这些数值用于排查指标，精确结论依赖前述代数推导和整数验算。

~~~sh
./guard.sh python3 src/exact_split.py checks/split_k_1_6.json --tamper
./guard.sh python3 src/split_audit.py checks/split_k_1_6.json
~~~

[初始数值探索](src/projective_split.py)、[核空间拟合](src/split_refit.py)和[三次域投影](src/split_point.py)可说明系数表的来源。构造时将 239 个变量按 163 条独立线性约束消元，在 76 个剩余变量中增大正定余量。[拟合日志](logs/split_refit_k.log)和[投影日志](logs/split_point_k_1_6.log)记录了 489 阶整数系统及全部接触等式代回。上述复验不依赖拟合程序、数值零空间或迭代精度。


## 5. 更强的有理系数

沿用第 2、3 节中的全部物理恒等式和式 (4) 的九次矩阵检验，只改 \(\eta\) 和对应的六个乘子。对 \(\eta=89/500\) 得到
\[
                \boxed{f+0.178\,m_0\le s .}                         \tag{6}
\]
[第二份三次域数据](checks/split_k_89_500.json)的公共分母位长为 275。使用第 4 节原坐标的同一个独立检验器，得到与表中完全相同的九个秩、核维数，五项篡改也全部检出。见[重建记录](logs/split_point_k_89_500.log)、[精确验算](logs/exact_split_k_89_500.log)和[另作的 120 个物理样本](logs/split_audit_k_89_500.log)。物理收缩核对的最大误差小于 \(6.42\cdot10^{-15}\)。

这也解决了式 (1) 自身的等号问题。因为 \(m_0\ge0\) 而 \(89/500>1/6\)，式 (1) 取等当且仅当 \(m_0=0,\ f=s\)。同理，任何严格小于 \(89/500\) 的系数都有同一等号分类。式 (6) 的等号也由第 7 节的更强结论确定。[数值余量](logs/split_refit_sharp.log)在 \(0.18\) 为负，只说明此次拟合没有给出可用乘子。

~~~sh
./guard.sh python3 src/exact_split.py checks/split_k_89_500.json --tamper
./guard.sh python3 src/split_audit.py checks/split_k_89_500.json
~~~

## 6. 独立特征多项式检验

[第二个程序](src/split_charpoly.py)只导入 Python 标准库，不导入第一套检验器、选基程序或拟合程序。它另取 \(k=2/s\)，
\[
 k^3=17k^2+4k-4,\qquad
 2s=4+17k-k^2,\quad s^2=21+16k-k^2,\quad
 8\gamma=2+15k-k^2 .
\]
读取原始整数后三层一次换基，公共分母乘二。三次式在 \((3/8,2/5)\) 上严格递减并变号，故用该区间隔离 \(k\) 即可。

令 \(J\) 交换参考位与第一输出。因为 \(\Pi=(I-J)/2\)，式 (4) 的第一行等价于 \((J\otimes I_8)X_0(J\otimes I_8)=-X_0\)。式 (2) 的行空间也可改为 \(T,JT,TJ,JTJ\) 的张成空间，其中 \(T\) 默认作用在参考位。程序以整数 Gram–Schmidt 构造正交补投影的正整数倍 \(W\)，检验 \(W^2=dW\)、消去关系和迹，再用 \(WMW\) 检验受限正性。此时仍用 64 个下标，多出的零方向不影响秩。

对每个实对称连通块，设
\[
     B_0=I,\qquad e_j=\operatorname{Tr}(M B_{j-1})/j,\qquad
     B_j=e_j I-M B_{j-1}.
\]
由行列式的 Newton 恒等式，\(\det(I+tM)=\sum_j e_jt^j\)。每次整数除法逐项检验余数为零。若全部 \(e_j\ge0\)，由于 \(e_0=1\)，该行列式在 \(t>0\) 上严格为正。有负本征值 \(\lambda\) 时会在 \(t=-1/\lambda\) 处为零，故半正定。秩等于最大的非零系数下标。若 \(B_j=0\) 则其后系数全零，可提前结束。这与正主元消元使用了不同的判定方法。

[第二套验算记录](logs/split_charpoly.log)中，两份数据均给出秩 \(40,40,14,22,18,15,22,23,22\)，独立特征多项式最大阶数为 30。另以一个奇异半正定和三个不定例测试递推判定。

~~~sh
./guard.sh python3 src/split_charpoly.py checks/split_k_89_500.json checks/split_k_1_6.json
~~~

## 7. 最终系数与加强式本身的全部等号

在完全相同的假设下，最终得到
\[
 \boxed{\displaystyle f+\frac{3561}{20000}m_0\le s,\qquad
        f+\frac{3561}{20000}m_0=s
        \iff m_0=0,\ f=s.}                                           \tag{7}
\]
系数 \(3561/20000=0.17805\)。等号右侧已经由[稠密正规形](DENSE_EQUALITY.md)与[三维直和分类](FRAMES.md)解出。结论包括 \(K^*L_j=0\) 而 \(E\) 非投影的等距门，此时先使用第 1 节的投影扩维。原始态的三个标量 \(r,v,m_0\) 在扩维中保持，故等号结论也传回原态。

**上界。** 第三组[三次域数据](checks/split_k_3561_20000.json)的分母位长为 278。由[拟合](logs/split_refit_k_3561_20000.log)确定候选后，[489 阶整数求解](logs/split_point_k_3561_20000.log)精确代回。依次使用[正主元消元](logs/exact_split_k_3561_20000.log)、[另一生成元下的特征多项式](logs/split_charpoly_k_3561_20000.log)，九个秩与第 4 节完全相同。五项篡改被拒绝。再以[120 个物理样本](logs/split_audit_k_3561_20000.log)逐项检查式 (2) 至 (5)，最大差小于 \(6.30\cdot10^{-15}\)，其中 66 个样本的 \(m_0>10^{-7}\)。

**等号。** 仅知两端各有九个相同的秩不足以判断核空间。令 \(\eta_0=89/500,\ \eta_1=3561/20000\)，将两份数据的所有矩阵按实际分母取精确算术平均，系数为 \(7121/40000\)。第 3 节所有九个待验矩阵关于数据及 \(\eta\) 仿射，限制的空间固定，所以中点处对应矩阵恰是两端矩阵的平均。[逐个三次域重构](src/split_kernel_cmp.py)和[验算记录](logs/split_kernel_cmp.log)表明，[中点数据](checks/split_midpoint.json)的九个秩也完全相同。

若 \(A_0,A_1\succeq0\)，则 \(\ker(A_0+A_1)=\ker A_0\cap\ker A_1\)。三者秩相同即有两端核空间相同。把这一事实分别用于九个矩阵。式 (5) 中各正半定配对的另一因子只由物理门和态决定，和 \(\eta\) 无关。对受限矩阵，先取同一正交基写在 \(\mathcal N_\sigma\) 上，另一因子的像在该空间内。两个正半定矩阵的迹配对为零等价于一个的像落在另一个的核内。因此若 \(\eta_1\) 处式 (5) 为零，九项必须各自为零，且在 \(\eta_0\) 处仍全部为零。相减得到 \((\eta_1-\eta_0)m_0=0\)，即得 (7)。反方向直接代入。

这个共同核还说明 \(0.17805\) 不是这套不等式能达到的极限。在共同核的正交补上，九个矩阵在 \(\eta_1\) 处均严格正定。沿两份系数表确定的仿射直线向前延伸一个充分小的正长度，核不变且九项仍正半定，线性约束也保留。因此存在统一的 \(\epsilon>0\) 使系数 \(0.17805+\epsilon\) 仍可行。这里不指定该长度，也不声称得到最优系数。

~~~sh
./guard.sh python3 src/exact_split.py checks/split_k_3561_20000.json --tamper
./guard.sh python3 src/split_charpoly.py checks/split_k_3561_20000.json checks/split_midpoint.json
./guard.sh python3 src/split_audit.py checks/split_k_3561_20000.json
./guard.sh python3 src/split_kernel_cmp.py
~~~

中点的[独立特征多项式复验](logs/split_charpoly_midpoint.log)也给出同样的九个秩。最终系数组的[整批回执](logs/split_strict.log)包含原始整数文件的 SHA-256 及三项命令的退出时间。
