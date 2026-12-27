# 传输矩阵上的单比特方向与最近等 Gram 矩阵

在正 Takagi 支撑上写 \(X=x>0,\ Z=Kx,\ E=K^*K\)。\(Z\) 的输出为第二物理比特和私有位。沿用[保真度比较](TRANSFER_PAIR.md)的 \(D=I_2\otimes x,\ P=A^*\Pi_- A,\ J\) 为残余指标上的部分转置，
\[
             h=\tfrac12\|\sqrt D(P-JP)\sqrt D\|_F^2 .
\]
对任意单位方向 \(n\in\mathbb R^3\)，取单比特酉矩阵 \(O\) 使 \(O^*\sigma_3 O=n\cdot\sigma\)。写
\[
          (O\otimes I)Z=\binom{B}{C},\qquad
          d_n=\frac{v-2\|CB^*\|_1}{2}.
\]
这里下标 1 是迹范数。\(d_n\) 与对两条本征线所选的相位无关。

**定理。** 对每个方向分别有
\[
                 \boxed{ f+4h\le s+4\gamma d_n .}                  \tag{1}
\]
因此只须一条方向满足 \(\gamma d_n\le h\) 即可排除严格违例。更具体地，

* 若存在 \(n\) 使 \(K^*((n\cdot\sigma)\otimes I)K=0\)，则 \(f\le s-4h\)。若此时 \(f=s\)，则 \(m_0=0\)，活动部分必是[三维等号块](DENSE_EQUALITY.md)的直和。
* 若 \(K\) 在活动支撑上的秩至多为一，则 \(f<s\)。这是对传输矩阵的秩作限制，允许态的秩任意大。
* 若存在严格违例，则三个厄米矩阵 \(K^*(\sigma_j\otimes I)K\) 必须在实数域上线性独立，且 \(\sum_{j\ge2}\sigma_j(Z)^2>h/\gamma\)。末式中的 \(\sigma_j(Z)\) 为从大到小的奇异值。

## 1. 一条方向上的距离

\(d_n\) 是 \(Z\) 到在方向 \(n\) 上两个输出行组具有相同列 Gram 矩阵的集合的**平方距离**。在 \(O\) 基中，任意这样的矩阵都可写成 \([M; VM]\)，其中 \(V\) 为私有位的酉矩阵。这是相同列 Gram 矩阵之间的等距映射在正交补上的延拓，允许秩亏。固定 \(V\) 时有
\[
 \min_M \big(\|B-M\|_F^2+\|C-VM\|_F^2\big)=\tfrac12\|VB-C\|_F^2,
 \qquad M=(B+V^*C)/2.
\]
再对 \(V\) 极分解，\(\max\operatorname{ReTr} C^*VB=\|CB^*\|_1\)，即得公式。于是 \(d_n=0\) 等价于 \(B^*B=C^*C\)，也等价于该方向的传输压缩为零，最后一步用 \(x\) 可逆。

任意秩一矩阵 \(Z'=u w^*\) 均能选一条这样的方向。选 \(n\) 垂直于三维实向量 \((u^*(\sigma_j\otimes I)u)_j\) 即可，零向量时任意轴均可。因此 \(\min_n d_n\) 不超过最佳秩一逼近的平方误差，即上面的奇异值尾和。若秩一时在原式取等，传输在每个等号块的秩为二，与假设矛盾。

## 2. 传输比较中的平方配方

令 \(Y\) 为任何满足该方向上等 Gram 条件的矩阵，在原基中分成两组 \(Y_0,Y_1\)。置
\[
        H=\tfrac12[Y_1,-Y_0]^*[Y_1,-Y_0],\qquad
        \Theta(H)=I_2\otimes\operatorname{Tr}_1 H-H.
\]
将 \(Y\) 左乘 \(O\otimes I\) 时，行拼接在右侧乘 \(\det(O) O^*\otimes I\)。所以 \(H\) 变为 \((O\otimes I)H(O^*\otimes I)\)。在这个基内，\(H\) 的两个对角块相同，故 \(\Theta\) 的作用恰是将两个非对角块取反。换回原基，
\[
      \Theta(H)=U H U^*,\qquad
      U=(n\cdot\sigma)\otimes I,\quad U^2=I,\quad UD=DU.
\]

取[秩约化](RANK_REDUCTION.md)中的平方配方，但固定辅助矩阵为 \(Y\)。其给出的传输项为
\[
   2\operatorname{ReTr}Z^*Y-\|Y\|_F^2=v-\|Z-Y\|_F^2 .
\]
将两种物理输出分别极分解，这个量至多为
\[
 F(DPD,H)+F(D^2-DPD,H+2UHU^*)-2\operatorname{Tr}H .
\]
由[保真度比较第一节](TRANSFER_PAIR.md)的两矩阵不等式，右边乘 \(4\gamma\) 再加 \(r+4h\) 至多为 \(s\)。取最近的 \(Y\) 得 (1)。

## 3. 等号为何迫使投影传输

这一步还适用于原 [保真度比较](TRANSFER_PAIR.md) 中更一般的条件 \(\Theta(H)=\mathcal U(H)\)，其中 \(Y=Z\)，且 \(\mathcal U\) 是那里允许的酉或反酉共轭。若 \(f=s\)，则 \(h=0\)，证明中的全部不等式必须取等。

回到构造两矩阵比较式时真实存在的辅助等距门。它的态为 \(y=D/\sqrt2\)，两组输入负压缩为 \(P,\mathcal U(P)\)，辅助正矩阵为 \(H/2,\mathcal U(H)/2\)。通过极分解分别实现两项根保真度。记该门的传输矩阵为 \(K'\)。取等时 [控制定理第六节](CONTROL_THEOREM.md) 的对角代理量达到 \(s\)，故 \(E'={K'}^*K'\) 是投影。这里用的是匹配块的正交像和 \(y=D_0+D_1+N\)，从而 \(E'\) 是前两个像上的投影，尚无须实性。

另一方面，平方配方等号迫使该辅助门用于取内积的两组矩阵恰为 \(K'y\) 的两个行组。按构造，其列 Gram 相加得到
\[
     yE'y=H+\mathcal U(H)
           = I_2\otimes\operatorname{Tr}_1 H
           = I_2\otimes(xEx)/2 .
\]
因为 \(y\) 可逆，\(E'=I_2\otimes E\)。故 \(E\) 是投影。[投影传输定理](PROJECTIVE.md) 给出 \(m_0=0\)，完成分类。

## 4. 数值复检

[原始行核对程序](src/spin_transfer.py)各用 96 个一般门、等 Gram 门和秩一传输门。它核对最近点、旋转、部分转置项、两种列 Gram 的和，并在其中 72 例实际构造两组辅助等距映射。[日志](logs/spin_transfer.log)的代数恒等式最大误差小于 \(3.70\cdot10^{-15}\)，辅助根保真度的最大差小于 \(2.47\cdot10^{-9}\)，后者来自秩亏样本。严格结论使用上面的手工等式与已验证的控制定理。

~~~sh
./guard.sh python3 src/spin_transfer.py
~~~

## 5. 按私有输出区分不同方向

单一方向还能推广到多个区块。令 \(P_j\) 是残余支撑的一组正交投影，和为 \(I\)，且 \([P_j,x]=0\)。选任意私有位测量 \(\{M_j\}\)，即 \(M_j\succeq0,\ \sum_jM_j=I\)，可写为 \(M_j=F_j^*F_j\)。每个区块选自己的单比特基 \(O_j\)。在下式中 \(B_j,C_j\) 按第二物理比特分成上下两组行。
\[
   \binom{B_j}{C_j}=(O_j\otimes F_j)ZP_j,\qquad
   T=\sum_j\left(\frac{\|B_j\|_F^2+\|C_j\|_F^2}{2}+
                              \|C_jB_j^*\|_1\right).
\]
则有一条**无条件的多块上界**
\[
                         r+4h+4\gamma T\le s .                       \tag{2}
\]
\(T\le v\) 由每组的迹范数上界和测量完备性得到。取一个区块即为式 (1)。

证明时，把原门的私有输出用等距映射 \(z\mapsto\bigoplus_j F_jz\) 扩大。这个变换与物理交换可交换，不改 \(r,v,h\)。对每个私有标号 \(j\)，只保留 \(P_j\) 的输入列，按第 1 节在 \(O_j\) 基中投到最近的等 Gram 矩阵，再转回原基。把结果按私有标号叠成辅助 \(Y\)。因各标号正交、各 \(P_j\) 幂等，
\[
                       \|Y\|_F^2=\operatorname{ReTr}(Z_{\rm enlarged}^*Y)=T .
\]
相应 \(H\) 按 \(I_2\otimes P_j\) 分块对角。各块的反射可拼成
\(U=\sum_j (O_j^*\sigma_3 O_j)\otimes P_j\)。
这是厄米酉矩阵，与 \(D\) 可交换，并且 \(\Theta(H)=UHU^*\)。重复第 2 节证明得到 (2)。当 \(T=v\) 时最近点误差为零，故若再有 \(f=s\)，第 3 节的取等分类仍成立。

### 私有位最优辨别的特例

取一组 \(x\) 的本征基 \(e_j\)，\(P_j=e_je_j^*\)。写
\(\rho_j=\operatorname{Tr}_{\rm second}|Ze_j\rangle\langle Ze_j|\)，其迹的总和是 \(v\)。每块只有一个输入方向，故总可选单比特基使上下行组等 Gram。式 (2) 变为
\[
    r+4h+4\gamma\,p_{\rm guess}\le s,\qquad
    p_{\rm guess}=\max_{M_j\succeq0,\ \sum M_j=I}
                          \sum_j\operatorname{Tr} M_j\rho_j .        \tag{3}
\]
这里的辨别成功量未除以 \(v\)。无须解测量优化也能得到显式条件。将 \(Z\) 在原基的上下行记作 \(Z_0,Z_1\)，构造
\[
     W=[Z_0,Z_1],\quad B=\sqrt{W^*W},\qquad
     \Pi_j=I_2\otimes e_je_j^* .
\]
取极分解 \(W=V B\)。用 \(M_j=V\Pi_j V^*\) 作测量，将像之外的余投影加给任意一项。这部分在所有 \(\rho_j=W\Pi_jW^*\) 上均得零。因 \(V^*W=B\)，
\[
 p_{\rm guess}\ge\sum_j\|\Pi_j B\Pi_j\|_F^2
               = v-\sum_{j\ne l}\|\Pi_j B\Pi_l\|_F^2 .
\]
于是严格违例必须在**每一组** \(x\) 的本征基中都满足
\[
              \sum_{j\ne l}\|\Pi_j B\Pi_l\|_F^2>h/\gamma .           \tag{4}
\]
若 \(E\)、三个 \(K^*(\sigma_j\otimes I)K\) 及 \(x\) 两两可交换，取共同本征基，\(W^*W\) 的四个残余块在此基下全为对角阵，因而 (4) 左侧为零，排除超越。若 \(x\) 的谱简单，只须前四个矩阵各自与 \(x\) 可交换。这里的本征基仅用来构造测量和 \(U\)，不重新指定原态的 Takagi 实结构。

该推论允许三个 Pauli 压缩线性独立。例如取残余和私有维数各为 3，在活动列上令 \(W_0 e_j=q_j\otimes e_j\)，三个 \(q_j\) 分别为 \(+Z,+X,+Y\) 本征态。令 \(A\) 在两个测试支上分别用 \(W_0 D_\theta,W_0 D_\theta^*\)，并把测试位原样送到第一输出，\(D_\theta=\operatorname{diag}(e^{i\theta_j})\)，所有角在 \((0,\pi/2)\)。于是 \(K=W_0\operatorname{diag}(\cos\theta_j)\)，三个自旋压缩独立且对角，\(E\) 非投影。取 \(x\) 在同一基对角。没有一条共同的消去轴，但私有位可完美辨别三列。

[分块复检](src/flag_transfer.py)覆盖 72 个多维分块、72 个单列分块及上述三列例。包含非实的重根投影、非投影测量和根矩阵公式。首次抽检错误地将旋转作用在私有位，[原日志](logs/flag_transfer.log)已保留。改正张量顺序后[最终记录](logs/flag_transfer_final.log)最大恒等式误差小于 \(4.33\cdot10^{-15}\)，根矩阵测量误差小于 \(6.67\cdot10^{-16}\)。

~~~sh
./guard.sh python3 src/flag_transfer.py
~~~
