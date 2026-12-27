# 偏迹谱的两端都必须有质量

取无符号物理交换，正 Takagi 对角阵 \(x\)，\(\operatorname{Tr}x^2=1\)，只保留活动列。记
\[
 P=A^*\Pi_- A,\qquad G=\operatorname{Tr}_{\rm test}P
   =I-\tfrac12(R_{00}+R_{11}),\qquad E=K^*K .
\]
这里 \(\Pi_-=(I-S)/2\)。\(0\le G\le2I\)。下述结论适用于任意秩、任意实复等距门。

| 条件 | \(f\) 的严格核验上界 | 整数矩阵数据 | Bernstein 正定检验 | 物理核对 |
|---|---:|---|---:|---|
| \(G\preceq 0.93I\) | 5.1963918 | [hi93](checks/loc_hi93.json) | [7,685](logs/exact_loc_hi93.log) | [72 例](logs/loc_audit_hi93.log) |
| \(G\succeq 0.32I\) | 5.1957185 | [lo32](checks/loc_lo32.json) | [8,120](logs/exact_loc_lo32.log) | [72 例](logs/loc_audit_lo32.log) |

更强地，若 \(f\ge s\)，上述两种条件都必须以正的态权重失效。记 \(B_+\) 为厄米矩阵的正部，\(1_J(G)\) 为谱投影。
\[
\begin{array}{ll}
 \operatorname{Tr} x^2(G-0.93I)_+>0.00016128,&
 \operatorname{Tr} x^2 1_{(0.93,2]}(G)>0.00015072,\\[2pt]
 \operatorname{Tr} x^2(0.32I-G)_+>0.00170650,&
 \operatorname{Tr} x^2 1_{[0,0.32)}(G)>0.00533282 .
\end{array}
\]
因而 \(\lambda_{\max}(G)>0.93016128,\ \lambda_{\min}(G)<0.31829350\)，谱宽大于 \(0.61186778\)。不要求 \(G\) 与 \(x\) 可交换。

## 1. 正矩阵的配对

采用[三比特物理坐标](PHYSICAL_DUAL.md)与[连续相位证明](PHASE_BOUND.md)。记 \(C_{tu}=(-1)^t A_{u,1-t}\)，
\[
 D(M)=\sum_{a,b=0}^7 M_{ab} C_a^*C_b,\quad
 w=\alpha p+\beta\left[p-\tfrac12(V_{00}+V_{11})\right]+\zeta b/4 .
\]
则 \(D(\operatorname{mat}w)=Y=\alpha I+\beta G+\zeta E\)。对任意实对称正半定 \(M\) 及 \(h=\operatorname{vec}M\)，
\[
 0\preceq D(M)\preceq 2\|M\|_{\rm op} I,\qquad
 h^THw=\operatorname{Tr}D(M)xYx,\qquad
 h^TQw=\operatorname{Tr}D(M)x\bar Yx .
\]
第一式用 \(\sum_a C_a^*C_a=2I\)，后两式把加权 Gram 矩阵逐项展开。若 \(Y\succeq0\)，两项均非负。

取两个实正矩阵 \(M_H,M_Q\)，相应向量为 \(h_H,h_Q\)。在相位证明的式 (3) 中，从 \(K_\sigma\) 减去
\[
          \operatorname{sym}((h_H+\sigma h_Q)w^T).
\]
其余各项和全实轴正性检验保持不变。将矩阵按物理对 \(j,l\) 收缩后得**无条件**不等式
\[
 f+\operatorname{Tr}D(M_H)xYx+
          \operatorname{Tr}D(M_Q)x\bar Y x\le B=T+8\epsilon .       \tag{1}
\]
两份数据分别取 \((\alpha,\beta,\zeta)=(0.93,-1,0),(-0.32,1,0)\)，
\(T=5.1963118,5.1956385\)，均取 \(\epsilon=10^{-5}\)。因此在 \(Y\succeq0\) 时有表中的条件上界。

## 2. 权重结论

一般地写 \(Y=Y_+-Y_-\)。去掉 (1) 左端正部带来的非负迹，用 \(\operatorname{Tr}x^2\overline{Y_-}=\operatorname{Tr}x^2Y_-\)，得到
\[
            f\le B+2(\|M_H\|_{\rm op}+\|M_Q\|_{\rm op})\operatorname{Tr}x^2Y_- .
\]
两组范数的有理上界分别为 \((1.21282848201,0.80446515063)\) 及 \((0.00002803236,0.38789907150)\)。用 \(s\) 的隔离下端代入，再用两个 \(Y_-\) 的谱上界 \(1.07,0.32\) 除，得开头的四个严格下界。[检验器](src/localizer_support.py)对每个范数候选 \(a\) 用整数消元验证 \(a I-M\) 正定，随后只用分数运算。见[日志](logs/localizer_support.log)。

## 3. 复验细节

令 \(\xi=|01\rangle-|10\rangle,\ L=\xi\otimes I_2,\ N=I_2\otimes\xi\)。每组数据的 loc 是八个整数，前后四元组各除以 \(10^{11}\) 后按
\[
  M=aLL^T+b(LN^T+NL^T)+cNN^T+3d\,\Pi_{\rm sym}^{(3)}
\]
还原。最后一个投影是三比特完全对称子空间的投影。两次均独立检查整个 \(8\times8\) 矩阵的正定性。ineq 的分母是 \(10^6\)。[整数复验](src/exact_localizer.py)除表中的多项式验证外，每份还有 64 个无穷尾部角点、4 个分别破坏乘子、常数或条件的负对照。[独立物理收缩](src/localizer_audit.py)直接用原门构造三组物理行和 \(G\)，实复共各 72 例的恒等式最大差依次小于 \(9.16\cdot10^{-15},1.02\cdot10^{-14}\)。这里核对的是带余项的等式，未要求随机门满足表中条件。

~~~sh
for tag in hi93 lo32
do
    ./guard.sh python3 src/exact_localizer.py "checks/loc_$tag.json" 1/100000
    ./guard.sh python3 src/localizer_audit.py "checks/loc_$tag.json" 1/100000
done
./guard.sh python3 src/localizer_support.py
~~~


## 4. 两个不同单态投影的联合限制

仍允许 \(G,E,x\) 互不交换。令 \(J=G+2E\)，取 \(Y=2.5I-J\)。将[这组数据](checks/loc_eg25.json)代入式 (1)，得到 \(T=5.1958863,\ \epsilon=10^{-5}\)。因此
\[
                J\preceq 2.5I \quad\Longrightarrow\quad
                f\le 5.1959663<s .
\]
[整数检查](logs/exact_loc_eg25.log)覆盖 5,626 个 Bernstein 正定矩阵和 64 个无穷尾部角点，四个负对照全部拒绝。[物理核对](logs/loc_audit_eg25.log)的 72 例最大误差小于 \(8.58\cdot10^{-15}\)。

取[投影传输证明](PROJECTIVE.md)中的等距编码 \(\mathcal C\)。令 \(P_1,P_2\) 为参考位与第一输出、第一输出与第二输出的两个单态投影，有
\[
             J=2\mathcal C^*(P_1+P_2)\mathcal C\preceq3I.
\]
确实，两个投影的等距列分别为 \(\xi\otimes I_2/\sqrt2,\ I_2\otimes\xi/\sqrt2\)，交叉 Gram 等于 \(-I_2/2\)。拼列矩阵的 Gram 的本征值为 \(1\pm1/2\)，故和投影的最大本征值为 \(3/2\)。此处不要求传输压缩本身是投影。

重复式 (1) 后谱权重的推导，两个乘子的范数分别至多为 0.01977531164 与 0.74902369361。由于 \((J-2.5I)_+\preceq0.5\,1_{(2.5,3]}(J)\)，[有理数核验](src/eg_support.py)和[输出](logs/eg_support.log)给出
\[
 \begin{aligned}
        f\ge s\ \Longrightarrow\quad
        &\operatorname{Tr}x^2(J-2.5I)_+>0.0006999224,\\
        &\operatorname{Tr}x^2 1_{(2.5,3]}(J)>0.0013998448,\qquad
         \lambda_{\max}(J)>2.5006999224 .
 \end{aligned}
\]
特别地，存在**同一个**残余单位向量 \(u\) 使
\(\langle G\rangle_u-1/2>2(1-\langle E\rangle_u)+0.0006999224\)。分别考察 \(G\) 和 \(E\) 的最大本征值不会给出这个共同方向。

~~~sh
./guard.sh python3 src/exact_localizer.py checks/loc_eg25.json 1/100000
./guard.sh python3 src/localizer_audit.py checks/loc_eg25.json 1/100000
./guard.sh python3 src/eg_support.py
~~~
