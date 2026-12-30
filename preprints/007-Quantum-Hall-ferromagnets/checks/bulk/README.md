# 稀释核心和横向自旋的有限球面核对

[固定物理劈裂的束缚问题](../../固定物理劈裂的束缚选题.md)中，单电荷和双电荷试探态在远处消耗的翻转数不同。以核心尺度 $A=16$ 为例，磁通 $m$ 从 $256$ 增到 $16384$ 时，单电荷的平均翻转数从 $33.04$ 增到 $94.62$，双电荷从 $19.43$ 增到 $23.95$。下文还用随机多体态核对了[横向自旋公式 (7)、(8)](../../复核/横向自旋恒等式与平面刚性.md)。这些计算检验有限尺寸公式和归一化，不能从中确定全空间的束缚能。

在本目录运行 `bulk.py`，需要 Python 3.10 以上版本及 NumPy。默认只读复算 [cores.csv](cores.csv) 的 28 行和 [fierz.csv](fierz.csv) 的 60 行。加 `--write` 会在检查通过后重写两表并回读。数值比较采用绝对容差 $10^{-10}$。

```powershell
python -X utf8 -B .\bulk.py
```

## 轴对称 Slater 态

令 $M=m+1$，$N=M-k$。按 $J_z=m/2-j$ 排列轨道 $j=0,\ldots,m$，填满下列正交归一的单粒子态得到占据投影 $\Pi$，
$$
 a_l|l,\downarrow\rangle-b_l|l+k,\uparrow\rangle,\qquad
 a_l^2=t_l,\quad b_l^2=1-t_l,\qquad
 \frac{t_l}{1-t_l}=\left(\frac A m\right)^k
 \frac{\binom m{l+k}}{\binom ml},\qquad 0\le l\le m-k .
$$
取 $a_l,b_l\ge0$，并约定 $t_{l<0}=1$，$t_{l>m-k}=0$。程序在 $\Pi$ 的四个自旋分块上分别左乘和右乘 $J_z,J_-$，利用 $\Pi$ 自伴计算
$$
 D=\sum_i\|[J_i,\Pi]\|_{\rm HS}^2
   =\|[J_z,\Pi]\|_{\rm HS}^2+\|[J_-,\Pi]\|_{\rm HS}^2 .
$$
对 $k=1,2,3,4$ 的样本，直接计算的 $kM-D$ 与 $k^2\sum_{l=-1}^{m-k}(t_l-t_{l+1})^2$ 相差小于 $4.1\times10^{-11}$。样本包括 $m=k$ 及 $A>m$ 的情形。

### 峰值、直接能和翻转数

用 $p=\sin^2(\theta/2)$ 表示纬度。令 $h_j$ 为 $I-\operatorname{tr}_{\rm spin}\Pi$ 的对角元，$\rho$ 为相对于 $d\sigma=d\Omega/(4\pi)$ 的缺电子密度。则
$$
 h_j=t_{j-k}-t_j,\qquad \rho(p)=M\sum_{j=0}^m h_j\binom mj p^j(1-p)^{m-j},
 \qquad \int\rho\,d\sigma=k .
$$
若 $h_{j_*}$ 最大，在 $p=j_*/m$ 处取值就有
$$
 A\rho(j_*/m)/M\le A\|\rho\|_\infty/M\le A h_{j_*}.
$$
表中 `A_peak_sample` 和 `A_peak_upper` 分别是这两个端点。物理面积密度为 $\rho/(2\pi m\ell_B^2)$。半径 $\sqrt{m/2}\,\ell_B$ 的球上，$p=A/m$ 对应的北极弦距为 $\sqrt{2A}\,\ell_B$。

`direct_g` 是以 $g$ 为单位的缺电子直接能 $U$，保留均匀项 $k^2/\sqrt{2m}$。`flips` 是向下电子数的期望 $\bar K=\sum_{l=0}^{m-k}t_l$。下表沿 $m=A^2$ 比较核心大小，方括号给出缩放后密度峰值的区间，端点向外取整。

| $k$ | $A$ | $A\lVert\rho\rVert_\infty/M$ | $\sqrt A\,U$ | $\bar K/A$ |
|---|---|---|---|---|
| 1 | 8 | $0.88889$ | 0.37457 | 1.53649 |
| 1 | 32 | $0.96970$ | 0.33989 | 2.64773 |
| 1 | 128 | $0.99225$ | 0.33052 | 3.91721 |
| 2 | 8 | $[1.2671,1.4629]$ | 1.64799 | 1.01359 |
| 2 | 32 | $[1.2929,1.3451]$ | 1.53214 | 1.35153 |
| 2 | 128 | $[1.2976,1.3107]$ | 1.50237 | 1.49481 |

两类样本中，峰值和直接能分别与 $M/A$ 和 $1/\sqrt A$ 的尺度相符。翻转数的差别可直接从占据系数看出。当 $A\to\infty$，$A/m\to0$，$(l+1)/A\to s>0$ 时，$t_l\to1/(1+s^k)$。对 $k=2$，有 $t_l\le1/(1+((l+1)/A)^2)$，故 $\bar K/A\to\pi/2$。对 $k=1$，$t_l=A(1-l/m)/(l+1+A(1-l/m))$。把分子和分母中的 $1-l/m$ 同时换成 $1$，每项增加至多 $A/m$，求和得到 $\bar K/A=\log(m/A)+O(1)$。

### 直接能的计算

令 $\mathsf P_\ell$ 为 Legendre 多项式。轴对称性和球谐加法定理给出
$$
 R_\ell(j)=M\binom mj\int_0^1 p^j(1-p)^{m-j}\mathsf P_\ell(1-2p)\,dp,\qquad
 U=\frac1{\sqrt{2m}}\sum_{\ell=0}^m\left(\sum_j h_jR_\ell(j)\right)^2 .
$$
程序从 $R_{-1}=0$，$R_0=1$ 开始，按下式计算各阶矩，
$$
 \ell(M+\ell)R_\ell(j)
 =(2\ell-1)(m-2j)R_{\ell-1}(j)-(\ell-1)(M-\ell+1)R_{\ell-2}(j).
$$
由[相干轨道的球谐权重](../multiple/README.md)，向量 $R_\ell$ 互相正交，范数平方为
$$
 b_\ell=\frac M{2\ell+1}\prod_{s=1}^{\ell}\frac{M-s}{M+s}.
$$
因此从第 $\ell$ 阶起尚未计入的平方和不超过 $b_\ell\sum_j h_j^2$。程序在这一界小于 $10^{-14}$ 时停止。对 $m\le6$，用[原始库仑矩阵元](../check.py)另算 $\frac12\sum_{i,j}v_{ij,ij}h_i h_j$，与 $U$ 的最大绝对偏差小于 $2.7\times10^{-15}$。

## 随机多体态的横向自旋

取 $m=2,3,4$，$N=M-1$，每个向下自旋数 $K=0,\ldots,m$ 各取一个归一化的复高斯随机向量。以占据数基逐个施加产生、湮灭算符，费米符号由目标模式之前的已占模式数决定。对 $y=(1-x\cdot z)/2=0,1/8,1/2,7/8,1$ 分别同时旋转 $x,z$，只平均轨道方向。两个方位角各用 $2m+1$ 个等距节点，极角余弦用 $m+1$ 个 Gauss–Legendre 节点。两点投影乘积的旋转表示最高阶为 $2m$，方位角平均后只剩次数至多 $2m$ 的 Legendre 多项式。这一求积已覆盖所需各阶。

写横线表示上述平均，置 $r=(1-y)^m$，$D_x=n_{x\uparrow}+n_{x\downarrow}-1$，$s_x^+=c^\dagger_{x\uparrow}c_{x\downarrow}$。`F` 由 $\mathcal T(|u_x\rangle\langle u_z|)\psi$ 的范数平方直接计算，$\mathcal T$ 是扣除轨道迹的二次量子化。`DD` 和 `spin_dot` 是 $\overline{\langle D_xD_z\rangle}$ 与 Pauli 归一化的 $\overline{\langle\mathbf s(x)\cdot\mathbf s(z)\rangle}$。分别核对
$$
 F=\tfrac12(1-\overline{\langle D_xD_z\rangle}
              -\overline{\langle\mathbf s(x)\cdot\mathbf s(z)\rangle})+r,
 \qquad \overline{\langle[s_x^+,s_z^-]\rangle}=\frac{m-2K}{M}r .
$$
第二式的左边是 `commutator`。程序也在平均前核对局域对易子，特意给第二个相干轨道加了独立相位。记表中 `B` 为 $B=\overline{\langle s_x^-s_z^+\rangle}$，`HH` 和 `PP` 为 $C_h$ 和 $C_n$，其中 $C_b=\overline{\langle b_x b_z\rangle}$，$h_x=1-n_{x\uparrow}$，$n_x=n_{x\downarrow}$。将对易子代入第一式，得到
$$
 M(F+2B+C_h+C_n)=(2K+1)(1+r).
$$
`hole_pair` 和 `down_pair` 分别用两个向上电子的产生算符和两个向下电子的湮灭算符求得范数平方的平均 $P_h,P_d$。核对 $C_h-P_h=(K+1)r/M$ 和 $C_n-P_d=Kr/M$ 后，重叠项恰好消去。再从双占概率独立计算 `delta`，即 $\delta_m=M\overline{\langle n_{x\uparrow}n_{x\downarrow}\rangle}$。由此比较
$$
 F=\underbrace{\overline{\|(s_x^+-s_z^+)\psi\|^2}}_{\text{spin\_difference}}
   +\frac{1+2\delta_m}{M}-P_h-P_d .
$$
60 组比较中，对易子平均式的最大绝对偏差小于 $6.7\times10^{-16}$，最后一式小于 $8.4\times10^{-16}$。以 $m=4,K=1,y=1/8$ 为例，对易子贡献为 $0.23447265625$，$F=0.44054652291$。在这组样本中，忽略对易子会显著改变跃迁强度。
