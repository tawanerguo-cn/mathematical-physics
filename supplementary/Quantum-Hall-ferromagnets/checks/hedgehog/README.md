# 带一个净电荷时，自旋两点函数和手性的小球面核验

沿用[带电自旋纹理选题](../../带电自旋纹理选题.md)的方向约定。$P_x$ 是 $x\cdot\mathbf L$ 的**最高权**投影，$M=m+1$，$d=N-M$。因此 $d=+1$ 指多一个电子，若电子带电量为 $-e$，物理净电荷为 $-ed$。

在 $m=1,\ldots,6$ 的两个带电扇区，[程序](hedgehog.py)分别对角化原始弦长库仑哈密顿量，又另行构造[径向 Slater 行列式](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E5%B8%A6%E7%94%B5%E8%AF%95%E6%8E%A2%E6%80%81.md)。以下用 $d\sigma=d\Omega/(4\pi)$ 和 Pauli 归一化的局域自旋 $\mathbf s(x)$，考察自旋的一阶矩阵
$$
 B_{ai}=3\int x_i s_a(x)\,d\sigma(x)
       =\frac{6}{M(m+2)}\mathrm d\Gamma(\sigma_a\otimes L_i).
$$
代码把自旋指标排在轨道指标前面。第二个等号由旋转协变性给出，系数可对 $\int x_iP_x\,d\sigma(x)$ 乘 $L_i$ 取迹确定。若自旋场恰为 $x\mapsto Ax$，这个积分返回 $A$。量子算符的行列式取 Weyl 对称序
$$
 \chi=\frac16\sum_{a,b,c,i,j,k}\epsilon_{abc}\epsilon_{ijk}
                  \langle B_{ai}B_{bj}B_{ck}\rangle .
$$
即行列式每一项都平均了三个因子的六种排列。

**全部 24 个样本中，$\chi$ 的符号均为 $d$。** 下表给出两种电荷共有的数值。$S_{\rm tot}$ 是基态总自旋量子数，$S=M\int\langle D_x^2\rangle d\sigma(x)$ 衡量密度涨落，$D_x=\mathrm d\Gamma(I_2\otimes P_x)-1$。$C_1$ 是旋转平均自旋内积的第一阶 Legendre 系数。径向态的 $S=1$。

| $m$ | 基态 $S_{\rm tot}$ | 基态 $S$ | 基态 $C_1$ | 径向 $C_1$ | 基态 $d\chi$ | 径向 $d\chi$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | $1/2$ | 1.000000 | 0.750000 | 0.750000 | 0.750000 | 0.750000 |
| 2 | $0$   | 1.000000 | 2.000000 | 1.222222 | 2.000000 | 0.833333 |
| 3 | $1/2$ | 1.000000 | 1.687500 | 1.350000 | 1.073250 | 0.708750 |
| 4 | $0$   | 1.002229 | 1.860455 | 1.376000 | 1.446688 | 0.672000 |
| 5 | $1/2$ | 1.002159 | 1.660201 | 1.369048 | 1.117494 | 0.674603 |
| 6 | $0$   | 1.002990 | 1.704580 | 1.351312 | 1.285205 | 0.690984 |

偶数 $m$ 的这些基态都是自旋单态，故 $\langle B\rangle=0$，但 $\chi$ 仍有确定的手性。$m=2$ 时 $|\chi|=2$，已可看出有限尺寸的 $\chi$ 不受经典正交矩阵行列式的取值范围约束。两点函数也有明显的有限尺寸差异。例如 $m=6$、夹角 $\pi/2$ 时，基态和径向态的自旋内积依次为 $-0.204047$ 和 $0.040179$。这些数值核对了符号、归一化和两种态的区别，不能据此推断任意大球的基态结构。

## 如何覆盖简并的库仑基态

两体矩阵元和费米符号取自[全谱程序](../check.py)。固定 $m,d$，每份 $(S_{\rm tot},L_{\rm tot})$ 表示都恰有一个权落在 $2S_z=2L_z=m\bmod 2$。因此只需在这个权空间求最低本征值。六个磁通下该块的最低本征值均为单重，所得向量 $v$ 均被 $S_+$ 和 $L_+$ 湮灭。由此读出表中的总自旋，且 $L_{\rm tot}=S_{\rm tot}$。

偶数 $m$ 直接取 $v$，奇数 $m$ 取 $(S_- - L_-)v/\sqrt2$。程序核对所得向量及径向态都被 $\mathbf S_{\rm tot}+\mathbf L_{\rm tot}$ 的三个分量湮灭。自旋内积在自旋旋转下不变，因此在这些向量上固定北极和一条子午线即可计算空间整体旋转平均。平均后的两点算符、$\mathbf S_{\rm tot}^2$ 与 Weyl 行列式各自在独立的空间及自旋旋转下不变。基态只有一份不可约表示，所以这些量在整个基态空间的压缩都是标量。

径向态另由 $\boldsymbol\sigma\cdot\mathbf L$ 的正、负本征空间分别取外积得到。它的总自旋平方期望为 $m(m+2)/(2M)$，各尺寸都与多体直接计算一致。一般不能把它当作总自旋量子数确定的态。

## 两点函数与有序乘积

令 $y=\sin^2(\theta/2)$、$t=1-y$。固定 $x\cdot z=1-2y$，用横线表示整体空间旋转的 Haar 平均。记
$$
 \begin{aligned}
 D(y)&=\overline{\langle D_xD_z\rangle},&
 C(y)&=\overline{\langle \mathbf s(x)\cdot\mathbf s(z)\rangle},\\
 T(A)&=\mathrm d\Gamma(I_2\otimes A)-\operatorname{tr}A,&
 F(y)&=\overline{\|T(|u_x\rangle\langle u_z|)\psi\|^2}.
 \end{aligned}
$$
对 $E=|u_x\rangle\langle u_z|$，用反对易关系和 $\sum_a(\sigma_a)_{\alpha\beta}(\sigma_a)_{\gamma\delta}=2\delta_{\alpha\delta}\delta_{\beta\gamma}-\delta_{\alpha\beta}\delta_{\gamma\delta}$ 展开，有
$$
 T(E)^\dagger T(E)
 =\frac{I+D_z-D_x}{2}
 -\frac{\{D_x,D_z\}+\sum_a\{s_a(x),s_a(z)\}}4+t^m I .
$$
其中 $\{A,B\}=AB+BA$。程序在 $m=2$ 的两个带电空间各用一对不对易、带复相位的相干投影核对整张矩阵。旋转平均可以交换两点，并使 $D_z-D_x$ 的均值消失，于是
$$
 \boxed{ F(y)=\tfrac12-\tfrac12[D(y)+C(y)]+t^m . }
$$
实际计算分别施加 $D$、$\mathbf s$ 和 $T$，再比较等式两边。径向态还有直接的行列式公式
$$
 F(y)=\frac{t^m+m+m^2y}{M^2},\qquad
 C(y)=\frac{m^2(1-2y+t^{m-1})+m(m+3)t^m}{M^2}.
$$
例如第一式来自占据投影 $P$ 的均值平方 $|\langle T(E)\rangle|^2=t^m/M^2$ 加上 $\operatorname{tr}[P E^\dagger(I-P) E]$，这里的 $E$ 省略了自旋恒等因子。

令 $D_\ell,C_\ell$ 是 $D(y),C(y)$ 在 $P_\ell^{\rm Leg}(1-2y)$ 前的系数。两函数次数至多为 $m$，故 $m+1$ 个 Gauss–Legendre 节点足以计算全部系数。程序核对
$$
 D_0=M^{-2},\qquad C_0=4\langle\mathbf S_{\rm tot}^2\rangle/M^2,
 \qquad C_1=\frac13\sum_{a,i}\langle B_{ai}^2\rangle ,
$$
并从 $D_\ell$ 按[密度能量公式](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E7%94%B5%E8%8D%B7%E9%9A%99%E4%B8%8E%E4%B8%AD%E6%80%A7%E9%9A%99.md)还原未减背景的两体能量。

还有一条独立检查可从 $D_\ell$ 恢复 $F(y)$。设 $p_\ell(y)$ 为 $E$ 在轨道矩阵空间第 $\ell$ 个角动量分量上的 Hilbert–Schmidt 范数平方。对二次型 $A\mapsto\|T(A)\psi\|^2$ 作旋转平均，各不可约分量上分别为常数乘以范数平方。相干投影相应分量在两方向的内积为 $p_\ell(0)P_\ell^{\rm Leg}(1-2y)$，故该常数为 $D_\ell/p_\ell(0)$。程序将 $\sum_i[L_i,[L_i,\cdot]]$ 对角化，逐一检查
$$
 \begin{aligned}
 p_\ell(y)&=\frac{(2\ell+1)(m!)^2}{(m-\ell)!(m+\ell+1)!}
 \sum_{k=0}^{\ell}\binom{\ell}{k}\binom{\ell+k}{k}y^k t^{m-k},\\
 F(y)&=\sum_{\ell=0}^m D_\ell\frac{p_\ell(y)}{p_\ell(0)} .
 \end{aligned}
$$

## 径向态的手性可用单粒子迹交叉核对

令 $j=m/2$，$J=j(j+1)$，$b=6/[M(m+2)]$。径向态的有限尺寸公式为
$$
 \boxed{\displaystyle
 \chi_{\rm rad}=d b^3\left[
 \left(\frac{2J}3\right)^3+\frac{4J^2}{3M}
             +\frac{J}{M^2}\left(8J-\frac{14}3\right)\right].}
$$
第一项含系数 $db^3$ 后为 $d(m/M)^3$，恰为 $\det\langle B\rangle$。另两项来自量子涨落。这个公式只涉及指定的 Slater 行列式。

为说明计算，记 $X_{ai}=\sigma_a\otimes L_i$，$G=\sum_a X_{aa}$，$R=(I+2G)/M$，占据投影 $P=(I+dR)/2$，$Q=I-P$。以下迹均在单粒子空间。行列式态的三个有序单体算符 $\mathrm d\Gamma(U),\mathrm d\Gamma(V),\mathrm d\Gamma(W)$ 的连通期望依次用
$$
 \operatorname{tr}(PU),\quad \operatorname{tr}(PUQV),\quad
 \operatorname{tr}(PUQVQW-PUQWPV)
$$
计算。这三个式子也可从 $\log\det(Q+P e^{uU}e^{vV}e^{wW})$ 取相应混合导数得到。

由于 $\operatorname{tr}(PX_{ai})=\mu\delta_{ai}$，$\mu=2dJ/3$，三个均值给 $\chi_{\rm rad}/b^3$ 贡献 $\mu^3$。一个均值乘一个二阶连通期望的三项之和为
$$
 -\frac{\mu}{2}\sum_{a,b}\operatorname{tr}(P X_{ab} Q X_{ba})
 =\frac{2\mu J}{M}.
$$
这里用到 $PGQ=0$，以及 $\sum_{a,b}X_{ab}X_{ba}=JI+G$ 和 $\sum_{a,b} X_{ab}G X_{ba}=JI+(J+1)G$。

对三阶项记 $\mathcal T(U,V,W)=\frac16\sum\epsilon_{abc}\epsilon_{ijk}\operatorname{tr}(U X_{ai}V X_{bj}W X_{ck})$。它具有循环对称性，在 $I,G$ 张成的二维空间内因而完全对称。三阶贡献为
$$
 \mathcal T(P,Q,Q-P)=\frac d4
       [\mathcal T(R,R,R)-\mathcal T(I,I,R)].
$$
逐项用 Pauli 乘法公式收缩自旋指标，再用 $\sum_i L_iL_aL_i=(J-1)L_a$ 和
$\sum_i L_iL_aL_bL_i=(J-2)L_aL_b+\delta_{ab}JI-L_bL_a$，可得
$$
 \big(\mathcal T(I,I,I),\mathcal T(G,I,I),\mathcal T(G,G,I),\mathcal T(G,G,G)\big)
 =MJ\left(-2,0,\frac{2(J-1)}3,\frac{2(3J-2)}3\right).
$$
代回并合并三类贡献即得上式。程序用完整的 $N$ 粒子向量和六种算符顺序直接求 $\chi$，与径向公式的最大绝对偏差小于 $1.1\times10^{-15}$。

## 数据与复算

- [summary.csv](summary.csv) 共 24 行。`ground` 和 `radial` 分别指库仑基态与径向态。`energy` 为 $\langle H_m\rangle/g$，`spin2` 为 $\langle\mathbf S_{\rm tot}^2\rangle$，`density_S`、`spin_l1`、`det_W` 分别为 $S,C_1,\chi$。
- [angles.csv](angles.csv) 共 120 行。每个样本给出 $y=0,1/4,1/2,3/4,1$ 的 $D(y),C(y),F(y)$。
- [multipoles.csv](multipoles.csv) 共 108 行。按 $\ell=0,\ldots,m$ 给出 $D_\ell,C_\ell$，可恢复任意夹角的两点函数。

在本目录运行 `python -X utf8 -B hedgehog.py` 即可只读复算。加 `--write` 会在全部检查通过后重建并回读三张表。实测为 Python 3.12.12、NumPy 2.4.1，BLAS 单线程，最大多体对角化块为 $119\times119$。统一绝对容差为 $10^{-10}$，接近零的数值保留舍入误差。平均后 Fierz 式、从 $D_\ell$ 恢复 $F$、从 $D_\ell$ 恢复能量的最大绝对偏差分别小于 $2.8\times10^{-15}$、$1.4\times10^{-13}$、$1.2\times10^{-14}$。
