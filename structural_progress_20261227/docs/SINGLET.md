# 交换负空间的秩一压缩与一个新增的严格间隙

本节假定 \(S=S_0\otimes I\)。在态的活动支撑上使用 [秩约化](RANK_REDUCTION.md) 的等距门 \(U=[U_0,U_1]\)，令
\[
 W_i=\frac{\langle01|-\langle10|}{\sqrt2}U_i,\qquad
 W=[W_0,W_1],\qquad P=W^*W,\quad Q_i=W_i^*W_i,\quad G=Q_0+Q_1 .
\]
行标号中保留私有位。\(P\) 是交换负空间的压缩，\(G=\operatorname{Tr}_{\rm test} P\) 在残余空间上作用。二者与态 \(X\) 的秩是不同的量。

**定理。** 对任意有限维，实门或复门，任一条件成立即有
\[
 \boxed{\quad f+\frac{m_0}{25}\le \frac{1039}{200}=5.195<s-\frac1{500}.\quad}      \tag{1}
\]

1. \(G\preceq 0.83I\)。
2. \(\operatorname{rank}P\le1\)。
3. 在某个测试轴上有 \(\alpha,\beta>0\) 使 \(Q_0/\alpha+Q_1/\beta\preceq I\)，其中 \((\alpha,\beta)\) 取第 4 节表中任意一行。

因此任何严格违例或原式等号，都必须用到至少两个独立的反对称输出方向，并且活动支撑上的 \(\|G\|_{\rm op}>0.83\)。本结论用于[局部定理](COLLISION.md)时，可让原三维等号块之外再有一个未用私有标号，允许附近的态增加秩。

## 1. 将交换项压到一个残余正矩阵

记 \(\|X\|_F=1,\ X^T=X\)，并取 \(E=K^*K\)。令 \(\eta=1/25\)，以 [整数检查](src/exact_singlet.py) 验证
\(g=953052060034318/10^{15}-\eta/2>\gamma-\eta/2\)。
由 \(0\preceq E\preceq I\) 和
\[
 1-2v+\|KXK^T\|^2
     =\|\sqrt{I-E}\,X\,\sqrt{I-E}^{\,T}\|^2\ge0
\]
得到 \(m_0\le2(1-v)\)，故
\[
                  f+\eta m_0\le r+4g v+2\eta .                       \tag{2}
\]
令 \(Z_{ij}=W_i X W_j^T\)。把 \(R_{ij}=\delta_{ij}I-2W_i^*W_j\) 代入[统一记号](STRUCTURE.md)的向量化式，直接相乘得到
\[
 \begin{aligned}
 r&=2-4\operatorname{Tr}(G XX^*)+
      4\sum_{ij}\langle Z_{ij},Z_{ji}\rangle_F\\
 &\le 2-4\operatorname{Tr}(G XX^*)+
      4\operatorname{Tr}(G X\bar G X^*) .                           \tag{3}
 \end{aligned}
\]
因为后一个迹就是 \(\sum_{ij}\|Z_{ij}\|^2\)，两式之差为 \(2\sum_{ij}\|Z_{ij}-Z_{ji}\|^2\)。在 \(\operatorname{rank}P\le1\) 时，\(W_i\) 的列均落在同一直线上，\(X\) 对称给出 \(Z_{ij}=Z_{ji}\)。在 Takagi 基中 \(X=x\) 正对角，进一步有
\[
      \operatorname{Tr}(G x\bar G x)\le \operatorname{Tr}(G x G x)
\]
因为 \(\sqrt x G\sqrt x\) 与其共轭有相等的 Frobenius 范数。最后一步只在第 4 节使用。

## 2. 任意一个残余方向的传输上界

对残余单位向量 \(\xi\)，记 \(z=\langle \xi,G\xi\rangle,\ b_\xi=\|K\xi\|^2\)。取测试位的一组基使两个向量 \(W_i\xi\) 正交，记 \(p_i=\|W_i\xi\|^2\)，故 \(p_0+p_1=z\)。这种共同旋转保持物理交换与传输范数。令 \(\zeta=K\xi/\|K\xi\|\)，当分母为零时结论显然。理想列 \(|i\rangle\zeta\) 的交换期望为 \(u_i\ge0\)，满足 \(u_0+u_1=1\)。将理想列和实际列分别投到交换的正负空间，使用 Cauchy 不等式，得
\[
 \sqrt{b_\xi}\le \frac{h_0+h_1}{2},\qquad
 h_i=\sqrt{(1-p_i)(1+u_i)/2}+\sqrt{p_i(1-u_i)/2}.
\]
因 \((h_0+h_1)^2/4\le(h_0^2+h_1^2)/2\)，且
\[
 h_i^2=\frac{1+(1-2p_i)u_i+
         \sqrt{1-(1-2p_i)^2}\sqrt{1-u_i^2}}2 ,
\]
有如下两条上界。
\[
 \begin{array}{ll}
 b_\xi\le V(z):=\dfrac34-\dfrac z4+\dfrac{\sqrt3}{4}\sqrt{z(2-z)}
       & (0\le z\le2),\\[3pt]
 b_\xi\le V_1(z):=\dfrac34+\dfrac12\sqrt{z(1-z)}
       & (\operatorname{rank}P\le1,\ 0\le z\le1).
 \end{array}                                                       \tag{4}
\]
第一行可由两个二元概率分布的根保真度平方的联合凹性得到。这里给出直接验证。函数
\(H(a,b)=ab+\sqrt{1-a^2}\sqrt{1-b^2}\) 的 Hessian 对角元非正，行列式为
\[
      \frac{1-H(a,b)^2}{(1-a^2)(1-b^2)}\ge0
\]
在开方内部成立，边界用连续性。故取两个 \((1-2p_i,u_i)\) 的平均 \((1-z,1/2)\) 即得第一行。若秩至多一，则 \(p_i\) 中一个为零，另一个为 \(z\)。在 \((h_0^2+h_1^2)/2\) 中舍去非正的 \(-\sum_i p_i u_i/2\)，并用 \(\sqrt{1-u_i^2}\le1\)，得到第二行。

## 3. 用各列的条件均值处理较小的 \(\|G\|\)

取 \(G\) 的特征基，记特征值 \(a_j\)，同时对 \(X\) 作相应的酉合同。令 \(t_j=\|X e_j\|^2\)，忽略零列。令
\[
 \xi_j=Xe_j/\sqrt{t_j},\qquad z_j=\langle \xi_j,G\xi_j\rangle.
\]
由对称性 \(\sum t_j z_j=\sum t_j a_j\)。因此在 (3) 中用任意 \(0\le d\le1\) 分摊线性项，有
\[
 r+4g v\le2+4\sum_j t_j
       \left(g b_{\xi_j}-(d-a_j)z_j-(1-d)a_j\right).                 \tag{5}
\]
每个右端对 \(a_j\) 仿射。给定 \(0\le a_j\le\Lambda\)，只需考察 \(a=0,\Lambda\)。写 \(q=d-a\)。直接对半圆上的线性函数取最大值得
\[
 \begin{aligned}
 \max_{0\le z\le2}(g V(z)-qz)
  &=3g/4-(q+g/4)+\sqrt{(q+g/4)^2+3g^2/16},\\
 \max_{0\le z\le1}(g V_1(z)-qz)
  &=3g/4+\left(\sqrt{q^2+g^2/4}-q\right)/2 .
 \end{aligned}
\]
第一行取 \((d,\Lambda)=(0.77,0.83)\)，第二行取 \((0.63,0.915)\)。在上述四个端点扣去 \((1-d)a\) 后，所得均小于
\((5.195-2-2\eta)/4\)。[检查器](src/exact_singlet.py)先确认开方右界为正，再以有理数平方逐个判定。这样已证明条件 1 以及条件 2 中的 \(\|G\|\le0.915\) 部分。


## 4. 两个测试分支各自保留一组物理坐标

下表覆盖 \(\mu\in[0,0.085]\)。每行的实际条件是
\(Q_0/\alpha+Q_1/\beta\preceq I\)。第三项定理可以直接使用任意一行。

| \(1000\mu\) | \(\alpha\) | \(\beta\) |
|---:|---:|---:|
| 0 到 20 | 1 | 0.020 |
| 20 到 35 | 0.980 | 0.035 |
| 35 到 45 | 0.965 | 0.045 |
| 45 到 55 | 0.955 | 0.055 |
| 55 到 65 | 0.945 | 0.065 |
| 65 到 70 | 0.935 | 0.070 |
| 70 到 75 | 0.930 | 0.075 |
| 75 到 80 | 0.925 | 0.080 |
| 80 到 85 | 0.920 | 0.085 |

先解释它为何补齐条件 2。若 \(P\) 秩一，在某个共同测试轴上，\(W_0,W_1\) 的行空间互相正交，\(Q_0,Q_1\) 分别至多秩一。这只需对 \(P\) 的唯一非零本征向量作两方 Schmidt 分解。记非零本征值或零为 \(\lambda,\mu\)，按 \(\lambda\ge\mu\) 排序，则 \(\lambda+\mu\le1\)，且 \(\|G\|=\lambda\)。若 \(\lambda>0.915\)，则 \(\mu<0.085\)。取含 \(\mu\) 的一行，其上下端点各除以 1000 记为 \(l,r\)，便有 \(\lambda\le1-l=\alpha\)，\(\mu\le r=\beta\)。由两个像空间的正交性得到所需矩阵不等式。

### 4.1 物理矩阵和三项标量约束

回到 \(X=x\) 的正 Takagi 基。沿用[控制定理第 2 节](CONTROL_THEOREM.md)的三行 \(Z_{i,a}\)，将 \(Y_{i,ab}=\sqrt x Z_{i,a}^* Z_{i,b}\sqrt x\) 的实 Frobenius Gram 矩阵记作 \(H\)，这是 \(18\times18\) 的实对称正矩阵。这里的 \(Y\) 已经左右乘上了 \(\sqrt x\)。坐标 \(e_{i,ab}\) 先排 \(i=0\)，再排 \(i=1\)，组内按 \(3a+b\) 排。写
\[
 \begin{aligned}
 p&=e_{0,00}+e_{1,11}+e_{1,22},\\
 a_i&=(e_{\bar i,11}+e_{\bar i,22}-e_{\bar i,12}-e_{\bar i,21})/2,\quad a=a_0+a_1,\\
 b&=\sum_i(e_{i,00}+e_{i,11}+e_{i,01}+e_{i,10}).
 \end{aligned}
\]
\(p\) 收缩为 \(x\)，\(a_i\) 收缩为 \(\sqrt{x}Q_i\sqrt{x}\)。故 \(p^THp=1\)，且
\[
 \begin{aligned}
 p^T H b &=4v+\sum_i\|U_{\bar i\bar i,i}\,x\|^2\ge4v,\\
 r&\le 2-4p^THa+4a^THa.
 \end{aligned}
\]
本式第一行中 \(U_{uv,i}\) 是物理位为 \(uv\)、测试位为 \(i\) 的私有输出块。定义
\[
    d_*= \alpha\beta p-\beta a_0-\alpha a_1 .
\]
其收缩为正半定矩阵，因为该行的矩阵条件成立。故
\[
                 h^T H d_*\ge0\quad(h=a_0,a_1,p).                  \tag{6}
\]
另有实正矩阵
\[
  M_{ij}(ac,bd)=H_{(i,ab),(j,cd)},\qquad ij=00,11,01.                \tag{7}
\]
这是 \(Z_{i,a}x Z_{j,c}^*\) 的实 Gram 矩阵，直接将四因子循环移位即可。两组输出可放在两个不同的私有空间中，(7) 对矩形乘积同样成立。

### 4.2 可逐行复算的矩阵恒等式

写 \(u\odot v=(uv^T+vu^T)/2,\ u^2=uu^T\)，设
\[
 B=(5.195-2-2\eta)p^2+4p\odot a-4a^2-gp\odot b .
\]
由 (2)、(3) 有 \(5.195-f-\eta m_0\ge\langle B,H\rangle\)。为证明非负，每行取[整数乘子](checks/singlet.json)除以 \(10^{11}\)。三个标量系数 \(c_h\) 作用于 (6)。五个正矩阵 \(N_j\) 依次作用于 (7) 中的 00 对称、00 反对称、11 对称、11 反对称、01 全空间。对单组取行基
\[
 \begin{aligned}
 B_s&=(e_{00},e_{11},e_{22},e_{01}+e_{10},e_{02}+e_{20},e_{12}+e_{21}),\\
 B_a&=(e_{01}-e_{10},e_{02}-e_{20},e_{12}-e_{21}).
 \end{aligned}
\]
相应地用 \(B_j=B_s,B_a,B_s,B_a,I_9\)。将 (7) 的线性映射记为 \(\mathcal R_{ij}\)，伴随输出在 18 维实对称坐标上取对称部分。最后检验
\[
 B'=B-\sum_h c_h\,h\odot d_*
     -\sum_j \mathcal R_{i_jj_j}^*(B_j^T N_j B_j).
\]
同时转置两个组内指标的置换 \(F\) 保持 \(H\)，且 \(H\) 消去
\(e_{0,00}-e_{0,11}-e_{0,22}-e_{1,00}+e_{1,11}+e_{1,22}\)，因为两列等距条件给出同一个 \(x\)。因此只需检验 \(B'\) 在该向量正交补内的 \(F=+1\) 空间和整个 \(F=-1\) 空间上的限制。维数分别是 11 和 6。两个限制正定即有 \(\langle B',H\rangle\ge0\)，与 (6)、(7) 合并证明 (1)。

[零浮点检查器](src/exact_singlet.py)使用标准库 Fraction 和无分数消元。九行各验 \(6,3,6,3,9,11,6\) 阶七个正定矩阵，同时验区间连续覆盖、非负标量、三次根方向和第 3 节四个平方不等式。[日志](logs/exact_singlet.log)记录 63 个正定性检验和五个篡改拒绝。[独立物理抽检](src/singlet_audit.py)另以实际等距门比较 (3) 两步、(4)、(5)、(6)、(7) 和原门收缩，[192 例](logs/singlet_audit.log)最大差 \(1.35\times10^{-14}\) 以内。

## 5. 局部结论与适用边界

在 \(m_0=0,\ f=s\) 的正规形中，设共有 \(h\) 个三维块。活动像的正交补，在每个用到的私有标号上只剩 \(t_a\otimes t_a\) 这一个交换正方向。每个完全未用的私有标号贡献一个负方向。因此在补空间上的交换负压缩的秩最多为 \(p_{\rm priv}-2h\)。若这个差为 0 或 1，新增态方向由 (1) 统一给出严格间隙，进而可应用[四阶证明第 6 节](COLLISION.md)。若差至少为 2，可在未用空间内再嵌入一个完整三维等号块，不能将这里的严格间隙直接外推。

本定理本身不要求接近等号门。若上述三个条件均失败，仅由这里的证明不能判定 \(f\) 与 \(s\) 的大小。

~~~sh
./guard.sh python3 src/exact_singlet.py
./guard.sh python3 src/singlet_audit.py
~~~

