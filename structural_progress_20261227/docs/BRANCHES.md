# 取差支的严格上界与取和支的等价约化

本节只研究无私有符号翻转，\(S=S_0\otimes I\)。两个参与方的私有维数和门允许不同。令
\[
 U_p=A,\quad U_q=SA,\qquad V_p=SB,\quad V_q=B,
\]
交换在各自空间上作用。\(A,B\) 可任取，两个响应之间仍有给定关系。四个响应完全独立的情形见[逐门验证](POLAR_CHECKS.md)，本节不把这种一般情形约化到同一个问题。

## 1. 两支的物理含义

记 \(R^A_{ij}=A_i^* S A_j,\ E_A=K_A^*K_A\)，另一方用 \(B\)。对矩形混合向量 \(X\) 写
\[
 \mathcal T_{AB}X=\sum_{ij}R^A_{ij}X\overline{R^B_{ij}},\qquad
 \mathcal V_{AB}X=2\gamma(E_A X+X\bar E_B).
\]
两个算子都厄米。对 \(\|X\|_F=1\)，以下把前一个的期望记为 \(r\)，后一个的期望记为 \(4\gamma v\)。下标 \(+\) 取两条混合列的输入为 \(X,X\)，下标 \(-\) 取 \(X,-X\)。有两项结论。

1. 对全部有限维和矩形向量都有
\[
     \boxed{\quad \mathcal V_{AB}-\mathcal T_{AB}
                       \preceq 5.18908732 I\prec s I .\quad}          \tag{1}
\]
2. 在这些响应关系下，若完整物理得分 \(W>w_2\)，则一定可在**取和支**找到严格超额，且必有某个无符号单门和对称态满足 \(f>s\)。因而若证明本文任务的全维单门原式，就能同时排除上述两响应由交换关联的整类物理超额。单有 \(f>s\) 未必能推出物理超额。

先看分支为何准确。取[端点 Schur 补](POLAR_CHECKS.md)的记号 \(F_{aj}=2J_a^*J_j\)。把裁判的两个比特和双方各自的两个物理位同时互换，是一个酉对合。它把 \(J_p\) 送到 \(J_q\)，把每个端点 \(J_a\) 右乘同一个自由两比特交换 \(S_{\rm free}\)，私有指标保持原状。故 \(F_{aq}=S_{\rm free}F_{ap}\)。端点的两个自由空间都使用相同次序，所以端点耦合 \(J\) 与此交换对易。消去端点后，取和与取差两支之间没有交叉项。

给定 \(\varepsilon=\pm1\)，写 \(u_a=F_{ap}X,\ w_a=\varepsilon F_{aq}X,\ z_a=u_a+w_a\)。由 \((sI-J)^{-1}=(sI+J)/(s^2-1)\)，将端点消去后，与 \(s\) 比较的实际二次型恰为
\[
 \begin{split}
  g_\varepsilon={}&\varepsilon r+4\gamma v-D_{\rm mix}-D_{\rm end},\\
  D_{\rm mix}={}&\frac{\gamma}{2}\sum_{a=0,1}\|u_a-w_a\|^2,\qquad
  D_{\rm end}=\frac{\gamma}{2(s+1)}\|z_0-z_1\|^2.                    \tag{2}
 \end{split}
\]
实际上 \(\sum_a(\|u_a\|^2+\|w_a\|^2)=4v\)，配方后的端点贡献为
\(2\{s(\|z_0\|^2+\|z_1\|^2)+2\operatorname{Re}\langle z_0,z_1\rangle\}/(s^2-1)\)，和 (2) 一致。由于端点块 \(sI-J\) 严格正定，\(W>w_2\) 当且仅当至少一支有 \(g_\varepsilon>s\)。这是阈值处的等价判别，不能将 \((4+g_\varepsilon)/16\) 直接当作固定向量得分。

## 2. 任意矩形向量都能放到单门对称态里

把私有和残余空间各自作正交直和，输入输出的测试位保持不变。定义
\[
      U=A\oplus B,\qquad
      Y=\frac1{\sqrt2}\begin{pmatrix}0&X\\ X^T&0\end{pmatrix}.
\]
则 \(Y^T=Y\)，范数仍为 1。按分块相乘，上三角块的作用为 \(\mathcal V_{AB}\pm\mathcal T_{AB}\)，下三角为它的转置，两者贡献相同。于是两支的 \(\varepsilon r+4\gamma v\) 都保持不变。特别是 \(A=B\) 时，也不需要原 \(X\) 有任何转置对称性。

物理亏量也保持不变。直和后的两份分量分别落在私有标签对 \((A,B)\) 和 \((B,A)\) 上，二者正交。交换参与方把 \(p,q\) 和端点 \(0,1\) 分别互换，至多附带整体符号 \(\varepsilon\)，使两项平方范数的值分别保持。因而 (2) 也可只研究同一门、对称态。这就把 (1) 的证明约化到单门对称态。

## 3. 负交换项的维数无关证明

采用[物理矩阵第 1 节](PHYSICAL_DUAL.md)的实 Gram 矩阵 \(H,Q\)。在正 Takagi 基中，
\[
  -r+4g v=\left\langle\tfrac{g}{2}(pb^T+bp^T),H\right\rangle
                -\left\langle\sum_{ij}V_{ij} V_{ji}^T,Q\right\rangle
\]
其中 \(g=953052060034318/10^{15}>\gamma\)。重排 \(\mathcal R(H),\mathcal R(Q)\) 均半正定，\(A_\sigma=(H+\sigma Q)/2\) 在原来各自的线性空间内。令
\[
 L_\sigma=\lambda pp^T-\tfrac g2(pb^T+bp^T)-\mathcal R(P_H)
       +\sigma\big(\textstyle\sum_{ij}V_{ij}V_{ji}^T-\mathcal R(P_Q)\big)
       +\epsilon I,\quad
 \lambda=5.189087,\quad\epsilon=10^{-8}.
\]
[两个有理乘子](checks/minus_dual.json)的分母为 \(10^{12}\)。[精确检查器](src/exact_negative.py)在原物理坐标中检验两个乘子正定，再把 \(L_\sigma\) 取对称部分并与交换两下标的共轭平均，在维数 61、60 的相应空间上逐项验证正的顺序主子式。这个平均保持与 \(A_\sigma\) 的内积。相加后用 \(p^THp=1\)，得到
\[
      -r+4\gamma v\le\lambda+\epsilon\operatorname{Tr}H
                  \le\lambda+32\epsilon=5.18908732 .
\]
最后使用 \(\operatorname{Tr}\mathcal R(H)=4\) 和
\(\operatorname{Tr}H=(2p)^T\mathcal R(H)(2p)\le32\)。由[整数日志](logs/exact_negative.log)，右端与 \(s\) 的间隙大于 \(0.00795\)，误换正号及错误降低阈值两项篡改都被拒绝。由第 2 节推广到任意矩形 \(X\)，得证 (1)。把 (1) 代入 (2) 即得第 1 节第二项。

## 4. 复数违例若存在，一定有实有理模型

令 \(\mathscr R(B)\) 表示把每个复元素替换为
\(\left(\begin{smallmatrix}\operatorname{Re}z&-\operatorname{Im}z\\\operatorname{Im}z&\operatorname{Re}z\end{smallmatrix}\right)\)。
把新实标号放在最内层私有或残余位置。令 \(D_0=\operatorname{diag}(1,-1)\)，记
\(\mathscr A(X)=\mathscr R(X)(I\otimes D_0)/\sqrt2\)。则
\[
  \mathscr R(B)\mathscr A(X)\mathscr R(C)
      =\mathscr A(BX\bar C),\qquad
  \mathscr A(X)^T=\mathscr A(X^T).
\]
\(\mathscr A\) 保持实 Frobenius 内积。物理交换、测试偏迹和共轭转置分别变为原交换带恒等私有标号、同样的偏迹和实转置。于是 \((U,X)\mapsto(\mathscr R(U),\mathscr A(X))\) 将私有维数加倍，严格保持 \(r,v,m_0\)。对 (2) 的每个端点输出，矩阵形如 \(A X B^T\) 的实线性组合。上述变换将每个固定自由比特块送为其 \(\mathscr A\) 像，两个亏量也分别保持。新态为实对称，允许不定号。

若有严格超额，先将复门乘一个公共相位，使矩阵没有本征值 \(-1\)，这不改变单门目标与两个亏量。它的实化也没有 \(-1\) 本征值。于是存在实反对称 \(C\) 使实化门为 \((I-C)(I+C)^{-1}\)。将 \(C\) 的独立元素与未归一化对称态用有理数逼近。用范数平方作分母，由连续性，足够接近时仍为严格超额。采用有理反对称矩阵的 Cayley 变换得到精确正交门，目标与 \(s\) 的比较只涉及有理数和三次根。这是一条存在性约化，未给出分母上界，也未发现原式的超额样本。


## 5. 独立核对

[矩形门测试](src/branch_audit.py)直接比较 72 对门，包括 144 个取和或取差的算例。对每例，分别计算原始矩形收缩、直和对称态和加倍私有维数后的实矩阵，并直接解端点的稠密线性方程。全部恒等式最大差 \(1.12\cdot10^{-15}\) 以内，跨支的各项内积最大绝对值 \(5.84\cdot10^{-17}\) 以内，见[日志](logs/branch_audit.log)。

[端点展开](src/bell_schur.py)另在 72 个门上直接从三比特块 \(C_a\) 的乘积 \(C_a x C_c^T\) 重建四组端点向量和两项亏量，最大差 \(1.34\cdot10^{-15}\) 以内，见[日志](logs/bell_schur.log)。首次核对的[数组形状问题](logs/bell_schur_shape.log)已经修复。初次优化探索在使用三角坐标前漏取了代价的对称部分，[旧结果](logs/bell_schur_asymmetric.log)已作废。修正后的有限网格结果也未达到 \(s\)，这里没有用网格值作连续界。

~~~sh
./guard.sh python3 src/exact_negative.py
./guard.sh python3 src/branch_audit.py
./guard.sh python3 src/bell_schur.py
~~~

