# 四粒子、四个基本准空穴时恰有 26 个零模

设 $E$ 是任意复椭圆曲线，单粒子线丛 $\mathcal L$ 的次数为 $8$，$D=p_1+\cdots+p_4$ 由四个互异点组成。在[选题](../../选题.md)的 $k=3,M=1,N=4$ 模型中，用 $Z$ 表示四体接触和这四处三体钉扎的联合核。则
$$
 \boxed{\dim Z=26.}
$$
这对任意平坦扭转成立。这里 $d=(2N+\deg D)/3=4$。把 [Ardonne 等的计数式 (31)、(D1)](https://arxiv.org/pdf/0802.0675#page=14) 外推到这个有限体系，得到
$$
 \frac52\sum_{j=1}^{4}\left(2\cos\frac{j\pi}{5}\right)^4
 =\frac52(14)=35.
$$
两者相差九态。以下直接求联合核的上下界，最后另给一组可以用整数运算复算的独立约束。

## 从四体接触得到下界

四电子空间 $\bigwedge^4 H^0(E,\mathcal L)$ 有 $\binom84=70$ 维。局部取相同的坐标和标架，写
$$
 \Psi(z_1,z_2,z_3,z_4)=
 \prod_{i<j}(z_i-z_j)\,G(z_1,z_2,z_3,z_4).
$$
$G$ 全纯对称。令 $B\Psi(x)=G(x,x,x,x)$。固定一个无零点的全纯微分，可以把对角线上的余切因子平凡化，于是 $B\Psi$ 是 $\mathcal L^{\otimes 4}$ 的截面。四体条件 $B\Psi=0$ 至多给出 $32$ 条独立方程。

再只除去前三名电子内部的三个差因子，令前三人都到 $x$，第四人在 $y$，所得首项记为 $T\Psi(x,y)$。在 $x=y$ 附近有
$$
 T\Psi(x,y)=(x-y)^3G(x,x,x,y).
$$
若 $B\Psi=0$，沿全对角线求导得到 $\sum_i\partial_i G=0$。由对称性，四项相等，故每一项都为零。因此 $G(x,x,x,y)$ 在 $y=x$ 至少还消失二阶。记 $\Delta\subset E^2$ 为对角线，便有
$$
 T\Psi\in H^0\!\left(E^2,
 (\mathcal L^{\otimes3}\boxtimes\mathcal L)(-5\Delta)\right).
$$
在 $x=p_i$ 钉扎等价于 $T\Psi(p_i,\cdot)=0$，因为远离 $p_i$ 时余下三个差因子均非零。固定第一因子后，这个截面属于 $H^0(E,\mathcal L(-5p_i))$，维数只有 $8-5=3$。故
$$
 \dim Z\ge 70-32-4\cdot3=26.
 \tag{1}
$$

## 三人重合后的截面至多有 20 维

以下两次用到 $E^2$ 上的截面计数。把次数为 $h$ 的线丛沿 $(u,v)\mapsto au+bv$ 拉回，其矩阵记为 $h\begin{pmatrix}a^2&ab\\ab&b^2\end{pmatrix}$。张量积对应矩阵相加。用 $E$ 上总面积为一的平坦面积形式和各线丛的常曲率度量，所得矩阵 $Q$ 就是第一陈形式的矩阵。若 $Q$ 正定，线丛为正。$E^2$ 的切丛平凡，故由 Kodaira 消没和 Riemann–Roch 公式，
$$
 h^0=\tfrac12\int_{E^2} c_1^2=\det Q.
$$

对 $\Psi\in Z$，四处钉扎又要求 $T\Psi$ 沿 $D\times E$ 消失。因而 $T|_Z$ 的像落在
$$
 H^0\!\left(E^2,
 \big(\mathcal L^{\otimes3}(-D)\boxtimes\mathcal L\big)(-5\Delta)\right).
$$
这个线丛的矩阵是
$$
 Q=\begin{pmatrix}20&0\\0&8\end{pmatrix}
 -5\begin{pmatrix}1&-1\\-1&1\end{pmatrix}
 =\begin{pmatrix}15&5\\5&3\end{pmatrix}.
$$
它正定，行列式为 $20$。所以 $\dim T(Z)\le20$。

## 在每一点都禁止三人重合，至多余下六态

$T|_Z$ 的核恰是无钉扎的费米三体零模空间。事实上，若 $T\Psi$ 恒为零，则 $G(x,x,x,y)$ 在 $y\ne x$ 时为零，延拓到 $y=x$ 就得到四体条件。由[环面三体定理 1](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/011-Torus-zero-modes/%E4%BB%BB%E6%84%8F%E7%8E%AF%E9%9D%A2%E4%B8%8A%E9%9B%B6%E6%A8%A1%E7%9A%84%E5%AE%8C%E5%A4%87%E6%80%A7.md)，这里 $N=4,L=2N$，三体核有六维。为使本例独立，下面只用一次配对留数重证所需的上界。

选择原点 $o$ 使 $\mathcal L\simeq\mathcal O_E(8[o])$。这是可能的，因为椭圆曲线上的乘八映射满射。写 $\Theta=\mathcal O_E([o])$，以 $\theta$ 记它的奇 theta 截面。令 $\Sigma=\sum_i z_i$，考虑交替亚纯截面
$$
 F=\frac{\Psi}{\prod_{i<j}\theta(z_i-z_j)^2}
 \quad\text{取值于}\quad \Sigma^*\Theta^{\otimes2}.
$$
例如用周期 $1,\tau$，将一个 $z_i$ 平移 $1$ 或 $\tau$ 后，分式的乘子依次为 $1$ 和 $\exp(-2\pi i\tau-4\pi i\Sigma)$，正是上式的线丛。$F$ 只可能在两人相遇处有简单极点。

令 $R(x,y,z)$ 为 $z_1=z_2=x$ 时 $(z_1-z_2)F(z_1,z_2,y,z)$ 的限制。若 $R=0$，交替性使每对留数都为零，故 $F$ 全纯。和映射的纤维紧致连通，全纯截面只能由和坐标拉回，这与交替性一起推出 $F=0$。因此 $\Psi\mapsto R$ 单射。

三体条件排除了 $R$ 沿 $x=y$ 和 $x=z$ 的极点。以 $x=y\ne z$ 为例，三人内部的 Vandermonde 因子在 $F$ 的分母中还剩一次，取留数后剩 $(x-y)^2$。局部对称分子在三人重合时为零，沿三人对角线求导可知它至少消失二阶，正好消去这两个因子。这样已在每个可能的极点除子的一般点检查了极点阶，因此乘掉 $y=z$ 处允许的简单极点后，截面处处全纯。

改用积坐标
$$
 u=x+z,\qquad v=y-z,\qquad w=z .
$$
此时 $2x+y+z=2u+v$，允许的极点在 $v=0$，均与 $w$ 无关。沿 $w$ 的全纯性使 $R$ 只依赖 $u,v$。记 $s(u,v)=2u+v$，则 $R$ 属于
$$
 H^0\!\left(E^2,s^*\Theta^{\otimes2}\otimes
                   \mathcal O_{E^2}(\{v=0\})\right).
$$
这个空间的矩阵 $\begin{pmatrix}8&4\\4&3\end{pmatrix}$ 正定，维数为 $8$。交换 $y,z$ 把 $(u,v)$ 送到 $(u+v,-v)$，保持 $s$ 不变。在允许简单极点的亚纯截面中，来自 $s^*H^0(E,\Theta^{\otimes2})$ 的两维全纯截面都在交换下不变。而 $R$ 在交换下变号，故它最多占 $8-2=6$ 维。

综上，$\dim Z\le 20+6=26$。结合 (1)，四体接触恰有 $32$ 条独立约束，每处钉扎恰再贡献三条。这个结论同时适用于所有上述参数。

## 一组有理数矩阵的独立复算

取光滑曲线 $E:y^2=x^3-x+1$，无穷远点为 $o$，$\mathcal L=\mathcal O_E(8[o])$。有理点记为 $P_n=[n](0,1)$，钉扎在 $P_1,\ldots,P_4$。取单粒子基
$$
 (1,x,x^2,x^3,x^4,y,xy,x^2y).
$$
它们在 $o$ 的极点阶互异，均不超过八。按四元递增下标的字典序排列 Slater 行列式，列号从 $0$ 开始。记 $J_h(P_n)$ 为上列函数在局部坐标 $t=x-x(P_n)$ 下的 $t^h$ 系数行。

每条方程在一列上的系数，是下述四行取该列指定的四个轨道所成的行列式。这正是沿重合电子作 Taylor 展开后，除去组内 Vandermonde 的首项，允许整行改变符号。

* 前 $32$ 条依次取 $n=1,\ldots,32$，在 $P_n$ 用 $J_0,J_1,J_2,J_3$。
* 后 $12$ 条按 $(i,j)$ 字典序取 $1\le i\le4,\ 5\le j\le7$，在 $P_i$ 用 $J_0,J_1,J_2$，末行用 $J_0(P_j)$。

取列 $0,\ldots,38,47,53,57,63,67$，得到 $44$ 阶子矩阵 $A$。[复算程序](verify.py)给出
$$
 \det A\equiv 13\pmod {73}.
$$
具体地，从 $(0,1)$ 起先取切线，随后每次过 $(0,1)$ 和当前点作弦。若斜率为 $m$，下一点是 $(x',-1-mx')$，其中 $x'=m^2-x$。在每个点用 $y(t)^2=(x+t)^3-(x+t)+1$ 逐阶求得 $y(t)$ 的前三阶系数。程序在模 $73$ 下逐次求逆，所有除数都非零，所得 $32$ 点互异。因此这些运算就是有理数矩阵的合法约化，非零余数证明 $\det A$ 在复数上也非零。这个证书单独给出该参数下的 $44$ 条独立约束。

在本目录运行即可，只需 Python 3.8 以上的标准库。

~~~powershell
python verify.py
~~~
