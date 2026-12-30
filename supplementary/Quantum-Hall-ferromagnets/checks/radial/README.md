# 一个局部带电纹理的能量上界

沿用[稀释极限选题](../../稀释极限选题.md)的 $W_m$ 和[球面模型](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E7%94%B5%E8%8D%B7%E9%9A%99%E4%B8%8E%E4%B8%AD%E6%80%A7%E9%9A%99.md)的 $d\mu=M\,d\Omega/(4\pi)$、$M=m+1$、$v=V/g$。下面的 $R$ 是轨道截断序号，球的物理半径已吸收在 $v$ 中。对 $1\le R\le m/8$ 和 $A>0$，构造一个只有前 $R+1$ 个轨道改变、恰少一个电子的 Slater 行列式。其占据投影 $\Pi$ 满足

$$
\boxed{\quad D(\Pi):=\sum_{i=x,y,z}\|[J_i,\Pi]\|_{\rm HS}^2
   \le m+4mA/R,\qquad
   \mathcal E_{\rm conn}(\Pi)\le\frac{C_m}{4(m+2)}D(\Pi).\quad} \tag{1}
$$

这里 $J_i$ 只作用在轨道上，$C_m=M\mathrm B(m+1,\tfrac12)/\sqrt{2m}$。$\mathcal E_{\rm conn}$ 是密度乘积中扣除均值乘积后对能量的贡献。若 $6A\le R$，平均电荷分布的库仑自能也有界，合起来得到

$$
\langle W_m(M-1)\rangle_\Pi\le
  \frac{C_m m}{4(m+2)}(1+4A/R)
  +\sqrt{\frac{M}{2m A}}-\frac1{\sqrt{2m}}. \tag{2}
$$

取 $A\to\infty$、$A/R\to0$，右边趋于 $\sqrt{\pi/32}$。以下分别计算轨道变化、连通项和自能。多个中心间的静电作用和轨道重叠需要另外控制。

## 1　阶梯算符只在截断处产生额外代价

记 $|l\rangle=|j,j-l\rangle$、$j=m/2$、$s_l=\sqrt{(m-l)(l+1)}$，于是 $J_-|l\rangle=s_l|l+1\rangle$。在满带向上极化态中取出 $0,\ldots,R$ 的 $R+1$ 个向上自旋轨道，换入 $R$ 个正交单位向量

$$
v_l=a_l|l,\downarrow\rangle+b_l|l+1,\uparrow\rangle,\qquad
\frac{a_l}{b_l}=\frac{\sqrt{Am}\,\chi_l}{s_l},\qquad
\chi_l=\min\{1,\max\{0,2(1-l/R)\}\},\qquad 0\le l<R.
$$

取 $a_l,b_l\ge0$、$a_l^2+b_l^2=1$，并对 $R\le l<m$ 取 $a_l=0,b_l=1$，这样全部占据向量就是 $v_0,\ldots,v_{m-1}$。设 $t_l=a_l^2$、$t_{-1}=1,t_m=0$。对自旋取偏迹后，轨道 $l$ 的平均电子数是 $1-t_{l-1}+t_l$，缺电子矩阵为

$$
H=I-\operatorname{tr}_{s}\Pi=\sum_{l=0}^{R}h_l|l\rangle\langle l|,
\qquad h_l=t_{l-1}-t_l,\qquad
\sum_l h_l=1,\qquad \sum_l l h_l=\sum_{l=0}^{R-1}t_l. \tag{3}
$$

令 $Q=I-\Pi$、$E_\pm=\|QJ_\pm\Pi\|_{\rm HS}^2$。对 $l<R$，$J_-v_l$ 的未占据分量只有沿 $w_{l+1}=b_{l+1}|l+1,\downarrow\rangle-a_{l+1}|l+2,\uparrow\rangle$ 的一项。其系数为

$$
s_l a_l b_{l+1}-s_{l+1}b_l a_{l+1}
=\sqrt{Am}\,b_l b_{l+1}(\chi_l-\chi_{l+1}).
$$

这也覆盖 $l=R-1$，此时 $w_R=|R,\downarrow\rangle$。其余已占据轨道在 $J_-$ 下仍落在占据空间。因 $0\le\chi_l-\chi_{l+1}\le2/R$ 且这些差的和为 $1$，

$$
E_-=m A\sum_{l=0}^{R-1} b_l^2 b_{l+1}^2(\chi_l-\chi_{l+1})^2
\le 2mA/R. \tag{4}
$$

在 $E_{-}-E_{+}$ 中，两个占据空间内的乘积取迹后抵消。用 $[J_+,J_-]=2J_z$ 和 (3) 得

$$
E_{-}-E_{+}=2\operatorname{Tr}(\Pi J_z)=-m+2\sum_l l h_l.
$$

对厄米的 $J_i$，有 $\|[J_i,\Pi]\|_{\rm HS}^2=2\|QJ_i\Pi\|_{\rm HS}^2$。横向两项之和为 $E_-+E_+$，而 $v_l$ 的两个轨道磁量子数相差 $1$，故 $\|QJ_z\Pi\|_{\rm HS}^2=\sum_l t_l(1-t_l)$。由此得到精确等式

$$
\boxed{\quad D(\Pi)=m+2E_{-}-2\sum_{l=0}^{R-1}t_l^2.\quad} \tag{5}
$$

其中一次项 $\sum_l t_l$ 恰好消去。代入 (4) 即得 (1) 的第一式。

## 2　用单自旋波谱控制任意行列式的连通项

在轨道矩阵空间定义无量纲单翻转算子

$$
\mathsf H_1 B=\frac12\iint v(x,y)[P_x,[P_y,B]]\,d\mu(x)d\mu(y)
  =C_m B-\iint v(x,y)P_xBP_y\,d\mu(x)d\mu(y).
$$

最后一个等号用了核的对称性和 $\iint vP_xP_y\,d\mu(x)d\mu(y)=C_m I$。作用在带自旋指标的矩阵时，$\mathsf H_1$ 对四个自旋块逐块作用。下文在轨道投影 $P_x$ 后省略自旋恒等算符。

任意 Slater 行列式的密度协方差由费米反对易关系给出

$$
\langle D_xD_y\rangle-\langle D_x\rangle\langle D_y\rangle
 =\operatorname{Tr}\big[\Pi P_x(I-\Pi)P_y\big],\qquad
 D_x=\mathrm d\Gamma(P_x)-1 .
$$

乘 $v/2$ 积分，用 $\Pi^2=\Pi$，即得

$$
\mathcal E_{\rm conn}(\Pi)
 =\tfrac12\left(C_m\operatorname{Tr}\Pi-\iint v\operatorname{Tr}(\Pi P_x\Pi P_y)\,d\mu(x)d\mu(y)\right)
 =\tfrac12\langle\Pi,\mathsf H_1\Pi\rangle_{\rm HS}. \tag{6}
$$

扣除均匀电荷只改变均值乘积，因为固定粒子数态的总电荷没有涨落。

在轨道角动量 $\ell$ 分量上，按[单自旋波式 (4)](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E5%8D%95%E8%87%AA%E6%97%8B%E6%B3%A2.md)，$\mathsf H_1$ 的本征值为 $\varepsilon_\ell=C_m\sum_{k=0}^\ell p_{\ell,k}(1-4^{-k}\binom{2k}{k})$。令 $\lambda_\ell=\ell(\ell+1)$，权重的相邻比给出

$$
(k+1)(m-k)p_{\ell,k+1}=[\lambda_\ell-k(k+1)]p_{\ell,k},
\quad 0\le k\le\ell,\qquad p_{\ell,\ell+1}=0 .
$$

对 $k$ 求和，左边为 $(m+1)\mathbb E k-\mathbb E k^2$，右边为 $\lambda_\ell-\mathbb E k^2-\mathbb E k$。所以 $\mathbb E k=\lambda_\ell/(m+2)$。由于 $1-4^{-k}\binom{2k}{k}\le k/2$，在 $k=0,1$ 时取等号，在 $k\ge2$ 时严格小于，

$$
\varepsilon_\ell\le\frac{C_m}{2(m+2)}\,\ell(\ell+1)
\quad(0\le\ell\le m), \tag{7}
$$

恰在 $\ell=0,1$ 取等号。轨道矩阵上的 $\sum_i[J_i,[J_i,\cdot]]$ 在同一分量上的本征值是 $\lambda_\ell$。逐块比较 (6) 与 (7) 得到 (1) 的第二式。

## 3　缺失电荷的峰值与自能

置 $u_l=(l+1)(1-l/m)$、$f_l=\chi_l^2$，约定 $u_{-1}=0,f_{-1}=1$。由 $t_l=Af_l/(u_l+Af_l)$ 可得

$$
h_l=\frac{A\left[f_{l-1}(u_l-u_{l-1})+u_{l-1}(f_{l-1}-f_l)\right]}
 {(u_l+Af_l)(u_{l-1}+Af_{l-1})},\qquad 0\le l\le R.
$$

因 $u_l-u_{l-1}=1-2l/m$ 在此范围内介于 $0$ 和 $1$，且 $0\le f_{l-1}-f_l\le4/R$，故 $h_l\ge0$。当 $l\le R/2$ 时，两个 $f$ 均为 $1$，有 $h_l\le1/A$。当 $l>R/2$ 时，分子至多 $5A$，分母的两个因子均至少为 $7R/16$，有 $h_l\le27A/R^2$。因此 $6A\le R$ 时，$0\le H\le I/A$。

在轨道空间取迹，得到缺失电荷密度 $q(x)=\operatorname{Tr}(HP_x)$。于是 $0\le q\le1/A$、$\int q\,d\mu=1$。固定 $x$，记 $r=|x-y|/2$ 和 $r_0=\sqrt{A/M}$。绕 $x$ 积掉方位角后，$d\mu$ 的径向测度是 $2Mr\,dr$。将 $1/r$ 拆成常数 $1/r_0$ 和余项，仅保留余项的正部，得到

$$
\sqrt{2m}\int v(x,y)q(y)\,d\mu(y)
\le\frac1{r_0}+\frac{2M}{A}\int_0^{r_0}(1/r-1/r_0)r\,dr
=2\sqrt{M/A}.
$$

再乘 $q(x)/2$ 积分，即得自能上界 $\sqrt{M/(2mA)}$。从自能扣掉常数球谐的 $1/\sqrt{2m}$，再加连通项得到 (2)。

## 4　小球面核验

[脚本](radial.py)对 $1\le m\le32$ 的全部 560 个 $(m,\ell)$ 用有理数核对权重归一化、一阶矩和 (7) 除以 $C_m$ 后的不等式及取等条件。另对四个小球面构造北极一个中心、南北极两个中心的投影。南极由绕轨道 $y$ 轴旋转 $\pi$ 得到，自旋基不动。两处修改的轨道支集连同各自相邻一层仍然不交，故投影可以直接拼合，$D$ 严格加倍。一般的库仑能量仍保留交叉项。

下表中 $d$ 是中心数，$\mathcal E_{\rm conn}$ 与上界均为整球的值。小尺寸用于检查有限维恒等式，未取 $A/R\to0$。

| $m$ | $R$ | $A$ | $d$ | $D$ | $\mathcal E_{\rm conn}$ | $C_mD/[4(m+2)]$ | $\langle W_m\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 1 | 1 | 15.500000 | 0.335529 | 0.522320 | 0.484673 |
| 8 | 1 | 1 | 2 | 31.000000 | 0.670707 | 1.044640 | 0.772629 |
| 16 | 2 | 1 | 1 | 36.127599 | 0.383167 | 0.653016 | 0.546779 |
| 16 | 2 | 1 | 2 | 72.255198 | 0.766334 | 1.306032 | 0.939422 |
| 24 | 3 | 1.5 | 1 | 52.186603 | 0.402695 | 0.645092 | 0.560439 |
| 24 | 3 | 1.5 | 2 | 104.373206 | 0.805389 | 1.290183 | 0.991308 |
| 32 | 4 | 2 | 1 | 74.775993 | 0.439740 | 0.702442 | 0.585221 |
| 32 | 4 | 2 | 2 | 149.551987 | 0.879480 | 1.404883 | 1.057094 |

[完整表](radial.csv)保留 $E_\pm$、缺失电荷最大本征值以及两种算法所得的连通项。第一种算法用[弦长势的两体矩阵元](../check.py)计算直接项与交换项。第二种把 $\Pi$ 的四个自旋块按轨道磁量子数差 $0,\pm1$ 分带，用各带上的角动量平方矩阵分出 $\ell$，代入单自旋波能量求 (6) 的右边。每一带最大只有 $33$ 维。双精度计算中，(5) 和 (6) 的最大绝对偏差分别小于 $2.85\times10^{-14}$ 和 $4.05\times10^{-14}$。扣去仿射项及常数球谐后的总能量与连通项加剩余静电能之差小于 $6.2\times10^{-14}$。

在本目录运行 `python -X utf8 -B radial.py` 即可只读核对，加入 `--write` 将在全部检查通过后更新并回读表格。实测使用 Python 3.12.12 和 NumPy 2.4.1，与上级核验脚本共用绝对容差 $10^{-10}$。
