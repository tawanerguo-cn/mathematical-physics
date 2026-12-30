# 两对电子的近似本征态和精确升算符

在两种模型的 $2\times2$ 和 $3\times3$ 环面上，**两对电子的第一正能级都由单对的第一正能级升上来，重数也相同**。另一个数值现象说明了[低能谱定理](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/006-Flat-band-superconductivity/%E5%8D%95%E5%AF%B9%E7%AD%89%E9%9A%99%E4%B8%8E%E5%A4%9A%E5%AF%B9%E4%BD%8E%E8%83%BD%E8%B0%B1.md)中取极限的必要性。把所有单对升上来的态去掉后，剩下的最低能量在四个样本中都严格介于 $\Delta_1$ 与 $2\Delta_1$ 之间。

取零扭角，$g=1$，模型 II 取 $\xi=1$。$\mathcal P_2$ 表示两对空间中 $\eta^-$ 的核。下表摘自[四组计算结果](sectors.csv)。

| 模型 | $L$ | $\Delta_1=\Delta_2$ | 两边各自的重数 | $\min\operatorname{spec}(H_2\vert_{\mathcal P_2})$ | $\dim\mathcal P_2$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | 2 | 0.2500000000 | 5 | 0.3048058984 | 20 |
| I | 3 | 0.1445649391 | 4 | 0.2484643027 | 1,215 |
| II | 2 | 0.1459632909 | 2 | 0.1643192009 | 20 |
| II | 3 | 0.1548771331 | 4 | 0.2264495276 | 1,215 |

## 零动量标号为何恰好贡献一份旧谱

沿用[上一级脚本](../check.py)的下带基、费米湮灭矩阵和动量标号。令 $M=L^2$，$d=\binom M2$。单对态是 $M\times M$ 矩阵，两对态是 $d\times d$ 矩阵。选取两扇区的相对整体相位，使升算符写成
$$
 E(A)=\eta^+A=\sum_{i=1}^M c_i^\dagger A c_i,\qquad
 E^\dagger E(A)=(M-2)A+\operatorname{tr}(A)I,
$$
其中 $c_i$ 从二粒子外积空间映到单粒子空间。因此 $E$ 在无迹部分除以 $\sqrt{M-2}$、在单位矩阵方向除以 $\sqrt{2(M-1)}$ 后给出等距映射。

脚本分别构造 $H_1,H_2$。在每个总动量块内，用全部 $2M$ 个物理轨道的密度 $N_x=\mathrm d\Gamma(F_x)$ 计算
$$
 H_r(A)=\tfrac r2 A-\sum_x N_x A N_x,\qquad r=1,2 .
$$
这里用到了 $N_x^2=N_x/2$。逐块比较 $H_2E$ 和 $EH_1$，最大 Hilbert–Schmidt 范数误差小于 $7.60\times10^{-15}$。再对 $E$ 做完整 QR 分解，求出 $\ker E^\dagger$ 上的压缩谱。将它与 $H_1$ 的谱合并、按重数排序，与直接求出的 $H_2$ 全部本征值比较，最大差小于 $3.39\times10^{-15}$。这检验了主文式 (24) 在 $k=2$ 时的分解。

## 两个反对称投影各给出一次归一化

记 $J(e_i\wedge e_j)=(e_i\otimes e_j-e_j\otimes e_i)/\sqrt2$，其中 $i<j$。对单对矩阵 $A,B$，写 $W(A,B)=J^\dagger(A\otimes B)J$。交换 $A,B$ 时左右两边的负号抵消。直接收缩一个指标可得
$$
 E^\dagger W(A,B)=\tfrac12
 \bigl(\operatorname{tr}(A)B+\operatorname{tr}(B)A-AB-BA\bigr),
 \qquad
 W(A,I/\sqrt M)=\frac{E(A)}{2\sqrt M}.
$$
所以给单对本征矩阵添加一个零动量标号，会得到相同能量的精确本征态。即使两个标号都非零，$E^\dagger W$ 在有限尺寸也可能不为零。

用 $JJ^\dagger=(I-\mathrm{Swap})/2$ 展开两次，得到精确内积
$$
 \begin{aligned}
 4\langle W(A,B),W(C,D)\rangle
  ={}&\langle A,C\rangle\langle B,D\rangle+
      \langle A,D\rangle\langle B,C\rangle\\
     &-\operatorname{tr}(A^\dagger C B^\dagger D)
      -\operatorname{tr}(A^\dagger D B^\dagger C).
 \end{aligned}
$$
单对矩阵按主文式 (8) 归一化后，前两项使重复标号的范数平方主项为 $1/2$，不同标号的为 $1/4$。每条交换迹可用两个算子范数和两个 Hilbert–Schmidt 范数控制，故固定标号时为 $O(M^{-1})$。脚本逐项核对了 4,250 个 Gram 矩阵元，含交换迹的公式最大误差小于 $9\times10^{-16}$。每组无序标号的 Gram 矩阵都满秩，$L=2,3$ 时分别为 10 和 45。

## 两个非零标号为何通常留下残差

取 $A=C_a,\ B=C_b$，记 $Z_{x,a}=[F_x,C_a]$。将每个 $Z_{x,a}$ 展成列向量，以 $x$ 编号组成矩阵 $T_a$。双重交换子分别落到两个因子上有两种顺序，恰好消去哈密顿量中的 $1/2$。因此
$$
 (H_2-\epsilon_a-\epsilon_b)W(A,B)
 =J^\dagger XJ,\qquad X=\sum_x Z_{x,a}\otimes Z_{x,b}.
$$
脚本用密度矩阵直接算左边，再用单对交换子算右边。[逐个动量的结果](modes.csv)中，110 个无序多重集的等式误差均低于 $5.67\times10^{-16}$。例如模型 I 在 $L=3$、$a=b=(0,1)$ 时，左边范数为 $0.035743$，与把两边相减得到的误差相差十多个数量级。

为核对主文式 (10) 和 (13) 的估计，脚本还检查了 $T_a$ 的算子范数不超过式 (10) 证明中两类局部小向量的最大长度之和，并逐行检查
$$
 \underbrace{\lVert J^\dagger X J\rVert_2}_{\text{residual}}
 \le \underbrace{\lVert X\rVert_2}_{\text{cross}}
 \le \underbrace{\min\bigl(
 \lVert T_a\rVert_{\rm op}\sqrt{2\epsilon_b},
 \lVert T_b\rVert_{\rm op}\sqrt{2\epsilon_a}\bigr)}_{\text{bound}} .
$$
这里的 $W$ 保留主文式 (11) 的归一化。`norm2` 记录其范数平方，`leading` 记录相应主项，`target` 是两支单对能量的和，`identity_error` 是残差恒等式两边之差的范数。动量分量取 $0,\ldots,L-1$。模型 I 的 $L=2$ 非零动量块顶本征值二重简并，构造 $W$ 时每块固定取 $(1,1)^{\mathsf T}/\sqrt2$，全谱计数时保留两支。

## 复算

在本目录用 Python 3 和 NumPy 运行 `python -B verify.py`。[脚本](verify.py)会重写两张 CSV。绝对容差为 $2\times10^{-11}$。这些小环面用于检查系数、矩阵恒等式和有限尺寸计重。热力学极限的误差阶、低能谱完整性与统一尺寸阈值仍须依据主文证明。
