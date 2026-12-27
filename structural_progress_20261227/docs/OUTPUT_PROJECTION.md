# 任意秩的物理输出投影不等式

> [连续相位界](PHASE_BOUND.md)进一步收紧任意谱的结论。这里的平坦谱和受限谱比判据仍单独使用。

令 \(x\) 为正 Takagi 奇异值对角阵，\(\operatorname{Tr}x^2=1\)，删除零方向。取 \(S=S_0\otimes I\)，包括所有有限秩、任意复门。以下两条界均通过原始物理坐标中的整数正定性检查。

| 范围 | 严格核验的有理上界 |
|---|---:|
| 任意 \(x\) | \(f\le52242537/10^7=5.2242537\) |
| 所有非零奇异值相等 | \(f\le51786707/10^7=5.1786707<s\) |

第二行即使在单态压缩非 PPT 时也成立。第一行改进了 [一般物理对偶](PHYSICAL_DUAL.md) 的 5.2375395032，但仍未达到 \(s\)。下面的投影及权重约束只用一次门的物理矩阵元。

## 1. 把交换输出投影回活动列

记 \(a=(t,u)\)，其中 \(t=0,1\) 是翻转后的测试位，\(0\le u<4\) 枚举两个物理位。令
\[
 C_{tu}=(-1)^t A_{u,1-t},\qquad E_{ab}=C_a^*C_b,\qquad Z_a=C_a\sqrt x .
\]
注意此处 \(E_{ab}\) 不含权重，[PHYSICAL_DUAL.md](PHYSICAL_DUAL.md) 所用的矩阵是 \(\sqrt{x}E_{ab}\sqrt{x}\)。沿用其中的 \(H,Q,A_\pm=(H\pm Q)/2,p,b,V_{ij},L_{ij},F,N_\pm\)。本节将两个核空间记作 \(\mathcal N_\pm\)。

写 \(u^+_{ab}=\operatorname{Re}E_{ab},\ u^-_{ab}=\operatorname{Im}E_{ab}\)，视作实矩阵。对每一符号定义
\[
 B^\sigma_{ab,cd}=\langle u^\sigma_{ab} x,u^\sigma_{cd}x\rangle_F ,\qquad B=B^++B^-.
\]
相应 \(A_\sigma\) 是 \(\sqrt{x}u^\sigma_{ab}\sqrt{x}\) 的 Gram 矩阵。\(B^\sigma\) 的像落在 \(\mathcal N_\sigma\)，因为取 \(x\) 的方式不影响由等距性得到的线性关系。\(A_\sigma\) 与 \(F\) 可交换，但 \(B^\sigma\) 通常不与 \(F\) 交换。

**三个物理约束如下。**

1. 对每一符号，\(B^\sigma\pm A_\sigma F\succeq0\)。确实，取任意实线性组合 \(M=\sum h_{ab}u^\sigma_{ab}x\)，右乘 \(F\) 对应于交换 \(a,b\)。因此二次型为 \(\|M\|^2\pm \sigma\langle M,M^T\rangle\)，非负。
2. 将 \(p^TH\) 改排成 \(8\times8\) 矩阵 \(\rho\)，即 \(\rho_{ab}=\operatorname{ReTr} x^2 E_{ab}\)。取 64 阶矩阵的首个测试位偏迹，得到
   \[
              \operatorname{Tr}_{t} B\ \preceq\ I_4\otimes\rho .       \tag{1}
   \]
   为证明此式，设 \(c_{ai}\) 为 \(C_a\) 的第 \(i\) 列，\(\Pi\) 为门的全部活动列的像投影。右侧减左侧的 \((u,a),(v,b)\) 元为
   \[
      \sum_i x_i^2\,\operatorname{Re}
      \langle |u\rangle c_{ai},(I-\Pi)|v\rangle c_{bi}\rangle .
   \]
   这是实内积 Gram 矩阵。取迹并用 \(\operatorname{Tr}\rho=2\) 得 \(\operatorname{Tr}B\le8\)。逐对用 \(2x_ix_j\le x_i^2+x_j^2\) 得 \(\operatorname{Tr}H\le\operatorname{Tr}B\)。
3. 若 \(x_{\min}/x_{\max}\ge q>0\) 且 \(c\ge(q+q^{-1})/2\)，则
   \[
      \frac{B^\sigma+F B^\sigma F}{2}\preceq c A_\sigma .             \tag{2}
   \]
   对任意线性组合的 \((i,j)\) 元，左右的权重分别为 \((x_i^2+x_j^2)/2\) 和 \(cx_ix_j\)。特别地，当全部正奇异值相等时 \(B=H\)。对每个 \(C_a^*C_b\) 都与 \(x\) 可交换的情形，同样有 \(B=H\)，第二条上界也适用。

## 2. 用六十四阶矩阵直接验证

给出 \(P_H,P_Q\succeq0\)，以及 32 阶 \(L\succeq0\)。令 \(Y=I_2\otimes L,\ \ell=\operatorname{vec}(\operatorname{Tr}_{4} L)\)，其中取迹的是四维物理位。则 (1) 给出
\[
           \langle Y,B\rangle\le p^TH\ell .
\]
若使用 (2)，另给出两个 64 阶实正半定矩阵 \(N_\sigma\)，它们与 \(F\) 可交换。不使用 (2) 时令 \(N_\sigma=0\)。提供两个实对称矩阵 \(U_\sigma\)，满足
\[
           Y+N_\sigma\pm U_\sigma\succeq0\quad\text{在 }\mathcal N_\sigma\text{ 上}.
\]
将它们分别与 \(B^\sigma\mp A_\sigma F\) 作内积，平均得到
\[
 \sum_\sigma\langle U_\sigma,A_\sigma F\rangle
 \le p^TH\ell+c\sum_\sigma\langle N_\sigma,A_\sigma\rangle .         \tag{3}
\]
因此，使用 [PHYSICAL_DUAL.md 式 (1)](PHYSICAL_DUAL.md) 中的 \(C,D,\mathcal R\) 与 \(\gamma\) 的有理上界 \(g\)，只需检查
\[
 \begin{aligned}
 K_\sigma={}& Tpp^T-C-\sigma D-\mathcal R(P_H+\sigma P_Q)
     -(p\ell^T+\ell p^T)/2\\
     &-cN_\sigma+ U_\sigma F +\epsilon I
 \end{aligned}
\]
的对称部分与其 \(F\) 共轭的平均在 \(\mathcal N_\sigma\) 上半正定。将两式分别与 \(A_\sigma\) 作内积后相加，再用 (3) 和 \(\mathcal R(H),\mathcal R(Q)\succeq0\)，得到 \(f\le T+\epsilon\operatorname{Tr}H\le T+8\epsilon\)。

在 \(B=H\) 时，可以直接用 (1)。此时将 \( -cN_\sigma+U_\sigma F\) 整项换成 \(+Y\)，无需额外乘子。

## 3. 检验文件

- [生成程序](src/leak_dual.py) 与 [转整数程序](src/export_projection.py) 用共同旋转压缩候选搜索。[独立验证](src/exact_projection.py) 只使用 Python 整数与有理数。传入文件中矩阵和 \(T\) 的分母为 \(10^{12}\)，参数 \(c\) 的分母为 \(10^6\)，取 \(\epsilon=10^{-7}\)。
- [一般门](checks/proj_free.json) 取 \(T=5.2242529\)。[非零奇异值相等](checks/proj_flat1.json) 取 \(T=5.1786699\)。[检验日志](logs/exact_projection.log) 包含两次篡改拒绝。检查器在 64 维原始坐标上执行限制，两个核空间基分别有 61 与 60 个向量。
- [投影公式抽检](logs/spin_leak.log) 另行检查了 20 个实复样本。用于计算的三比特旋转、数值优化器、随机抽检都不是上述推导的前提。


## 4. 一般非平坦奇异谱的排除区间

无需完全相等。用 (2) 的额外乘子，按同样步骤获得以下有理界。[逐项核验](logs/exact_spread.log) 中 \(c=1.14\) 一组已经略高于 \(s\)，保留以说明方法的边界。

| \(c\) | \(T\) | \(f\) 上界 | 原始物理乘子 |
|---:|---:|---:|---|
| 1.12 | 5.1952159 | 5.1952167 | [矩阵](checks/proj_spread1.12.json) |
| 1.134 | 5.1965125 | 5.1965133 | [矩阵](checks/proj_spread1.134.json) |
| 1.14 | 5.1970440 | 5.1970448 | [矩阵](checks/proj_spread1.14.json) |

因 \((3/5+5/3)/2=17/15<1.134\)，得到与秩和私有维数无关的必要条件
\[
         \boxed{\quad f\ge s\quad\Longrightarrow\quad
                        x_{\min}/x_{\max}<3/5 \quad} .
\]
这里最小值只在非零奇异值中取。即使 \(x\) 本身跨度更大，只要 \(C_a^*C_b\) 的每个非零矩阵元都连接比例至少为 \(3/5\) 的两个正奇异方向，(2) 仍逐项成立。因而达到边界还强制至少存在一对实际被这些物理块连接的远隔奇异方向。

