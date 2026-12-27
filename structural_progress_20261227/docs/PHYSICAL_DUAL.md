# 两个与维数无关的全局有理上界

> 本文保留最初的物理矩阵定义与计算。后续的[连续相位界](PHASE_BOUND.md)把第一行降至 5.2140491，[控制定理](CONTROL_THEOREM.md)把第二行降至精确的 s。

本节全部假设 \(S=S_0\otimes I\)。不要求零单失败、低秩、部分等距子块或靠近立方根边界。\(f\) 专指 \(r+4\gamma v\)。

| 适用范围 | 有理上界 |
|---|---:|
| 任意稠密实、复门及复对称态 | \(f\le6546924379/1250000000<5.23753951\) |
| 交换压缩在某个共同单比特基中分块对角 | \(f\le12997026453/2500000000<5.19881059\) |

第二行只要求 \((A_i)^* S A_j=0\) 在 \(i\ne j\) 时成立，限制到活动支撑后成立也可。单比特基同时作用于测试位和两个物理位。两行都高于 \(s\)。它们针对去掉端点亏量后的单门问题，不能用来更新原博弈的已知上界。

[零浮点验证器](src/exact_physical_dual.py) 只读 [一般乘子](checks/physical_dual.json) 与 [控制情形乘子](checks/control_dual.json)，并直接在原物理坐标中检验。所用 \(g=953052060034318/10^{15}>\gamma\)，\(\epsilon=10^{-10}\)。程序由三次式隔离验证 \(g\) 的方向，正定性逐项核查整数主子式，见 [笔记本原始日志](logs/exact_physical_dual_wsl.log) 和 [严格读表后的复验](logs/replay_updated.log)。后文所有实矩阵内积均按元素相乘求和，复矩阵内积取 \(\operatorname{ReTr} U^* V\)。

## 1. 原空间中的四组正矩阵

在 Takagi 基中记 \(x>0,\ \operatorname{Tr}x^2=1\)。门的物理块 \(A_{u,i}\) 以 \(u\) 表示两物理位，以 \(i\) 表示测试位，剩余尺寸为私有维数乘活动秩。对 8 个标号 \(a=(i,u)\)，设
\[
 Z_{i,u}=(-1)^i A_{u,1-i}\sqrt x,\qquad
 E_{ab}=Z_a^* Z_b .
\]
翻转测试位并加符号只约定坐标。现在定义下标 \(ab,cd\) 的两个 \(64\times64\) 实对称矩阵
\[
 H_{ab,cd}=\operatorname{ReTr} E_{ab}^* E_{cd},\qquad
 Q_{ab,cd}=\operatorname{ReTr} E_{ab}^* \overline{E_{cd}} .
\]
有 \(A_\pm=(H\pm Q)/2\succeq0\)，它们是 \(E_{ab}\) 实、虚部的 Gram 矩阵。令 \(F\) 交换每个下标对的次序。由 \(E_{ba}=E_{ab}^*\)，\(FHF=H,\ FQF=Q\)。

再令 \(\mathcal R(H)_{ac,bd}=H_{ab,cd}\)，\(Q\) 同理。这个重排自伴且为对合。有
\[
                  \mathcal R(H),\mathcal R(Q)\succeq0 .
\]
它们分别是 \(Z_aZ_c^*\) 和 \(Z_aZ_c^T\) 的实内积 Gram 矩阵，直接将四个因子按迹循环排列即可。下文不需要假设这些矩阵来自独立随机变量。

设 \(e_{ab}\) 为 64 维坐标基，\(\sigma(u)\) 交换两物理位，定义
\[
 \begin{aligned}
 L_{ij}&=\sum_u e_{(i,u),(j,u)},\qquad p=(L_{00}+L_{11})/2,\\
 V_{ij}&=\sum_u e_{(i,u),(j,\sigma(u))},\\
 b&=\sum_{i,j,t}(-1)^{i+j}e_{(i,1-i,t),(j,1-j,t)} .
 \end{aligned}
\]
\(L_{ij}\) 对应的矩阵是 \(\delta_{ij}x\)，因而 \(p^T H p=1\)。\(A_\pm\) 均消去 \(L_{01},L_{10},L_{00}-L_{11}\)，且 \(A_-\) 还消去 \(p\)。前一组向量的正交补记为 \(N_+\)，再与 \(p^\perp\) 交得到 \(N_-\)。

\(V_{ij}\) 对应的矩阵是 \((-1)^{i+j}\sqrt x R_{1-i,1-j}\sqrt x\)，\(b\) 对应 \(4\sqrt x K^*K\sqrt x\)。所以
\[
 r=\sum_{ij} V_{ij}^T Q V_{ji},\quad 4v=p^T H b,\qquad
 r+4g v=\langle C,H\rangle+\langle D,Q\rangle,\qquad
 C=\tfrac g2(pb^T+bp^T),\quad D=\sum_{ij}V_{ij}V_{ji}^T.               \tag{1}
\]

## 2. 一般门的精确主子式检验

令 \(P_H,P_Q\) 为 JSON 文件内整数矩阵除以 \(10^{12}\)，\(\lambda=5.2375395\)。验证器核对它们分别正定，并对
\[
 L_\pm=\lambda pp^T-C-\mathcal R(P_H)
                \mp(D+\mathcal R(P_Q))+\epsilon I
\]
取实对称部分，再与 \(F L_\pm F\) 的对称部分平均。在 \(N_\pm\) 的显式整数基上，所得矩阵分别为 61、60 阶正定矩阵。取对称部分和平均保持与 \(A_\pm\) 的内积不变。这里不要求取整后的外部乘子满足额外对称。

将这两条不等式分别与 \(A_\pm\) 取内积相加，使用两项重排后的正性，得到
\[
 f\le r+4g v\le\lambda+\epsilon\operatorname{Tr}H .
\]
因为 \(\operatorname{Tr}\mathcal R(H)=(2p)^T H(2p)=4\)，且 \(\operatorname{Tr} H=(2p)^T\mathcal R(H)(2p)\)，有 \(\operatorname{Tr}H\le4\|2p\|^2=32\)。代入即可。

## 3. 交换压缩分块对角时的三种物理输出

本节只用 \(R_{01}=R_{10}=0\)，允许 \(R_{00},R_{11}\) 是任意厄米压缩。按测试位 \(i\) 把门的四种物理块乘上 \(\sqrt x\)，分别记为
\[
 T_i=A_{ii,i}\sqrt x,\quad P_i=A_{i\bar i,i}\sqrt x,\quad
 N_i=A_{\bar i i,i}\sqrt x,\quad B_i=A_{\bar i\bar i,i}\sqrt x,\qquad \bar i=1-i .
\]
把 \(B_i\) 作为附加行叠到 \(T_i\) 下，\(P_{\bar i},N_{\bar i}\) 相应补零。这样保持同一测试位的交换项和归一化，传输式的右界只会增加非负量。以下 \(T_i\) 包括这组附加行。

构造两组矩阵 \(Z_i=(T_i,P_{\bar i},N_{\bar i})\)，记 \(Y_{i,ab}=Z_{i,a}^*Z_{i,b}\)，\(a,b\in\{0,1,2\}\)。对九维向量 \(u\) 写 \(Y_i(u)=\sum_{ab}u_{ab}Y_{i,ab}\)，\(Y_\pm=(Y_0\pm Y_1)/\sqrt2\)。后文使用下列九维坐标向量
\[
 D=e_{00},\quad P=e_{11},\quad N=e_{22},\quad T=e_{01}+e_{10},\quad
 B=e_{02}+e_{20},\quad J=e_{12}+e_{21},\quad t=D+P+N .
\]
归一化给出 \(Y_i(D)+Y_{\bar i}(P+N)=x\)，所以 \(Y_+(t)=\sqrt2 x,\ Y_-(D-P-N)=0\)。

令 \(U,V\) 为 \(Y_+,Y_-\) 的实内积 Gram 矩阵。对 \(R_{ii}\) 有
\(\operatorname{ReTr}(R_{ii} x\overline{R_{ii}} x)\le\|\sqrt x R_{ii}\sqrt x\|^2\)，由逐项 Cauchy 不等式即可。后者是 \(\|Y_i(D)+Y_{\bar i}(J)\|^2\)。同理，原传输量由两组 \(T_i+P_{\bar i}\) 给出，上述附加行只使其增大。故
\[
 \begin{aligned}
 t^T U t&=2,\\
 f&\le (D+J)^T U(D+J)+(D-J)^T V(D-J)
               +g\,t^T U(D+P+T).                                  \tag{2}
 \end{aligned}
\]
与第 1 节一样，\(\mathcal R(U+V)\) 与 \(\mathcal R(U-V)\) 均正半定。前者是同组乘积 \(Z_{i,a}Z_{i,b}^*\) 两个 Gram 矩阵之和，后者是两种异组乘积 \(Z_{i,a}Z_{\bar i,b}^*\) 的 Gram 矩阵之和。

## 4. 控制情形的精确检验

以 \(\mathsf B,\mathsf C,\mathsf Z\) 表示下列各向量按行排列的矩阵
\[
 \begin{aligned}
 \mathsf B&=(D,P,N,T,B,J),&\mathsf C&=(D+P,D+N,T,B,J),\\
 \mathsf Z&=(e_{01}-e_{10},e_{02}-e_{20},e_{12}-e_{21}).
 \end{aligned}
\]
因 \(Y_{i,ab}^*=Y_{i,ba}\)，转置对称和反对称的系数对应的像在实内积下正交。结合 \(Y_-(D-P-N)=0\)，可写成
\[
 U=\mathsf B^T M_0\mathsf B+\mathsf Z^T M_1\mathsf Z,\qquad
 V=\mathsf C^T M_2\mathsf C+\mathsf Z^T M_3\mathsf Z,\qquad M_j\succeq0.
\]
每个行基的 Gram 矩阵至少为单位矩阵，所以 \(\sum\operatorname{Tr}M_j\le\operatorname{Tr}U+\operatorname{Tr}V\)。后者为 \(\sum_{i,a,b}\|Z_{i,a}^* Z_{i,b}\|^2\)，不超过
\[
 3\sum_{i,a}\|Z_{i,a}^* Z_{i,a}\|^2\le3\|2x\|^2=12 .
\]
第一步用 \(\|\sum_a Z_{i,a}Z_{i,a}^*\|^2\le3\sum_a\|Z_{i,a}Z_{i,a}^*\|^2\)，第二步利用各项正半定且总和 \(2x\)。

令 \(Q_0,\ldots,Q_3\) 是控制文件中的有理正定乘子，取 \(\mu=2.59940529\)。从 \(\mu t^TU t\) 减去 (2) 的右侧，另减去以下非负量
\[
 \begin{aligned}
 &\langle Q_0,\mathsf B\mathcal R(U+V)\mathsf B^T\rangle+
 \langle Q_1,\mathsf Z\mathcal R(U+V)\mathsf Z^T\rangle\\
 &+\langle Q_2,\mathsf B\mathcal R(U-V)\mathsf B^T\rangle+
 \langle Q_3,\mathsf Z\mathcal R(U-V)\mathsf Z^T\rangle .
 \end{aligned}
\]
将得到的线性式写成 \(\sum_j\langle L_j,M_j\rangle\)。检验器逐一验证四个 \(L_j+\epsilon I\) 正定，阶数为 \(6,3,5,3\)。因此 \(f\le2\mu+12\epsilon\)，即第二个有理界。

## 5. 复算与边界

[一般门数值构造](src/spin_relax.py) 使用物理自旋旋转减少搜索维数。[控制门数值构造](src/controls_psd.py) 只优化两个三行物理块的 Gram 矩阵。[转为整数](src/export_physical_dual.py) 后，全部结论由第 2、4 节的不等式和全坐标消元支持。首次验证因取整不保留全部下标对称而拒绝；现对与实对称矩阵取内积的系数显式对称化。四个破坏目标值或乘子的测试均触发拒绝。两种有限维松弛的最优向量均未经物理等距分解，不能用作反例。

## 6. 达到边界必须满足的三个坐标范围

保留第 1 节的全部物理坐标。还可从同一组矩阵直接取出
\[
             m_0=2v-b^TQb/8 .
\]
这是因为 \(b\) 给出的矩阵为 \(4\sqrt{x}K^*K\sqrt{x}\)，其共轭配对恰好给出 \(16\|KxK^T\|^2\)。

对每组 \((a,c,h)\) 在第 2 节检验 \(af+cv+hm_0\)。把 (1) 的 \(C\) 换成 \((ag+(c+2h)/4)(pb^T+bp^T)/2\)，\(D\) 换为 \(aD-hbb^T/8\)，并使用 \(\epsilon=10^{-9}\)。因 \(a>0\)，用 \(g\) 代替 \(\gamma\) 仍是上界。三组乘子由 [导出程序](src/export_planes.py) 生成，独立的 [精确检查](src/exact_planes.py) 调用同一实际坐标检验器，见 [日志](logs/exact_planes.log)。

| 线性式 | \(\lambda\) | 含 \(32\epsilon\) 的有理上界 | 乘子 |
|---|---:|---:|---|
| \(0.399 f+v\) | 3.03717560 | 189823477 / 62500000 | [vhi](checks/vhi_dual.json) |
| \(0.665 f-v\) | 2.58044638 | 645111603 / 250000000 | [vlo](checks/vlo_dual.json) |
| \(1.379 f+m_0\) | 7.37375670 | 1843439183 / 250000000 | [mhi](checks/mhi_dual.json) |

若 \(f\ge s\)，直接代入得到
\[
 \boxed{0.87558<v<0.96356,\quad 1.52376<r<1.85913,\quad 0\le m_0<0.20704.}
\]
由 \(v\) 推 \(r\) 的上界时需保留第二行中 \(0.665 f\) 的依赖，利用 \(1-4\gamma\cdot0.665<0\) 再令 \(f=s\)。这些界严格收紧 [CORRIDOR.md](CORRIDOR.md) 的单坐标范围。那里不依赖外部乘子的小交换子、PPT 与 \(h\) 的联合判据仍单独有用。
