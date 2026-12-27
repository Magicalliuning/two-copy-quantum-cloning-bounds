# 传输效应不能接近标量

取 \(x>0,\ \operatorname{Tr}x^2=1\) 的 Takagi 支撑，\(E=K^*K,\ v=\operatorname{Tr}Ex^2\)。定义
\[
      u_E=\|\sqrt x(E-vI)\sqrt x\|_F^2
          =\operatorname{Tr}(ExEx)-v^2.
\]
这里没有把第二个 \(E\) 取共轭。特别是 \(u_E\) 没有直接用 \(m_0\) 替换。

**结论。** 任意有限维实复门满足 \(f<5.1858+2.5u_E\)。若 \(f\ge s\)，则
\[
 \begin{gathered}
 u_E>0.005193080,\qquad
 \lambda_{\max}(E)-\lambda_{\min}(E)>0.1441260560,\\
 \lambda_{\min}(E)<0.842090677,\qquad
 \lambda_{\max}(E)>0.892626670 .
 \end{gathered}
\]
特别地，支撑上的 \(K^*K\) 为标量时有统一的严格间隙。

## 1. 一个额外支撑面

在[连续相位证明](PHASE_BOUND.md)中，\(b\) 的收缩为 \(4E\)，因此 \(b^THb/16=\operatorname{Tr}(ExEx)\)。沿用[偏迹矩的证明](MOMENTS.md)并加入相应的系数，得到
\[
              f+4.6v-2.5\operatorname{Tr}(ExEx)\le7.2972993.        \tag{1}
\]
[整数数据](checks/moment_ev92.json)中的 coef 为 \((1,4.6,0)\)，more 的第四个系数为 \(-2.5\)，均在除以 \(10^6\) 后读取。取 \(\epsilon=10^{-5}\)。[整数核验](logs/exact_moment_ev92.log)的 Bernstein 正定矩阵共 7,395 个，尾部角点 64 个。[72 组物理核对](logs/audit_moment_ev92.log)的最大残差小于 \(9.33\cdot10^{-15}\)。

## 2. 推论

完成平方，得到
\[
 f\le 5.1812993+2.5\{(v-0.92)^2+u_E\}.
\]
若 \(f\ge5.1858\)，由相位界的两个平面
\[
      0.8 f-3.2708635\le v\le3.5493887-0.5f                       \tag{2}
\]
可知 \(5.1812993+2.5(v-0.92)^2<5.1858\)，只需代入区间的两个端点。\(f<5.1858\) 时直接用 \(u_E\ge0\)。这就证明了第一条不等式。

若 \(f\ge s\)，令 \(d=(s-5.1812993)/2.5\)。取 \(s\) 的严格有理下界代入 \(d\) 和 (2)，有 \(u_E\ge d-(v-0.92)^2\)。记 \(l,L\) 为 \(E\) 最小、最大本征值，则
\[
 u_E\le\operatorname{Tr}(E^2 x^2)-v^2
 \le(L-v)(v-l)\le(L-l)^2/4.
\]
第一步用 \(2x_ix_j\le x_i^2+x_j^2\)，第二步用 \((LI-E)(E-lI)\succeq0\)。代入 \(0\le l\le L\le1\) 得
\[
 l \le v-\frac{d-(v-0.92)^2}{1-v},\qquad
 L \ge v+\frac{d-(v-0.92)^2}{v}.
\]
两式右端均随 \(v\) 递增，导数符号分别由 \(0.08^2-d>0\) 与 \(0.92^2-d>0\) 给出。使用 (2) 的相应端点得到开头的严格数值。[分数运算脚本](src/e_variance_support.py)另行检验以上方向和端点，见[结果](logs/e_variance_support_final.log)。

~~~sh
./guard.sh python3 src/exact_moment.py checks/moment_ev92.json 1/100000
./guard.sh python3 src/moment_audit.py checks/moment_ev92.json 1/100000
./guard.sh python3 src/e_variance_support.py
~~~
