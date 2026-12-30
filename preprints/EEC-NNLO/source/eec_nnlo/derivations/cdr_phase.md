# 一般维数的五体双实切割与全角展开

本页的数学目标是把**整个五体切割**的角测量从连续积分改写为定系数有序级数，同时保留 $D$。给出收敛起始域和唯一延拓方法。完整 RR 的有限部还没有由这个级数数值求出。仅 [次级衰变的 55 个图对](cdr_decay5.md) 和 [部分三胶子图族](mi3.md) 等子集已单独推进到裸 Laurent 有限项。本页的传播子调节与 [初级线已经匹配的级数](primary_series3.md) 不同，两者不能重复相加。

## 1. 归一化和全色核

沿用 [约定](conventions.md)。设 $h=1-\epsilon=(D-2)/2$，$Q=1$。令
$$
 d\Pi_n=(2\pi/\Phi_2)^{n-2}d\Phi_n/\Phi_2,\quad
 \Phi_2=\frac{(4\pi)^\epsilon\Gamma(1-\epsilon)}{8\pi\Gamma(2-2\epsilon)},\qquad
 b_h(z)=\frac{[z(1-z)]^{h-1}}{\mathrm B(h,h)} .
$$
下列核的 Born 自旋分母固定为 4，已经含 $2^{-(n-2)}$，全同末态因子也已含。CDR 要把 $4$ 换成 $2(D-2)$，并装回 $g_s^2/a=8\pi^2 e^{\gamma_E\epsilon}(4\pi)^{-\epsilon}$ 与上式测度的相对因子。另乘且只乘一次
$$
 \mathcal N_n(h)=h^{-1}\left[e^{\gamma_E(1-h)}\Gamma(h)/\Gamma(2h)\right]^{n-2}.
$$
代码中 Projection.norm() 提供这个因子。各专题里写 $16\pi^2$ 的 $d\Pi_5$ 约定指四维基准。向 D 维推广时统一用本页公式。

|编号|外腿与输入|输出裸列|
|---|---|---|
|g|$q\bar q ggg$ 的[协变核与鬼切割](cdrg5.md)|FFF、FFA、FAA|
|i|同味四夸克加胶子[交换干涉](cdri5.md)|FFF、FFA、FAA|
|q|四夸克加胶子[直接平方](cdrq5.md)|FFf、FAf|
|s|不同电流的[双迹](singlet_eik.md)与 [cdrs5.py](../src/cdrs5.py)|S|

s 的 52 个乘积均用四个跨线 Lorentz 指标收缩，单位迹保持 4。两条链各指标出现一次，闭合一个不带外矢量的指标圈至少用两个不同指标，故次数至多二。以 $D=4,5,6$ 三个精确值重建每组分子。全体 RR 中 Fff 为零，因树最多有一次独立次级味求和。这个零不适用于其它切割。

[四维事件验证](../src/rr_all3_check.py) 另以横向振幅计算。对四夸克情形，设 $A,B$ 为两条电流在同一配线的全色矩阵，$A',B'$ 为交换反夸克后的矩阵。显式计算
$$
 \frac{\sum_{i<j}|e_i A+e_j B|^2+
 \sum_i e_i^2|A+B-A'-B'|^2/4}{32 N_c\sum e_i^2}.
$$
交换前四个标签作全平均，测量不变。三胶子部分直接收缩 $T^aT^bT^c$ 并乘 $1/(192N_c)$。六个事件、三种 $N_c$、四组电荷的两种末态，最大 $|\Delta|/(1+|\mathrm{ref}|)$ 各为 $4.44\times10^{-16}$ 与 $1.61\times10^{-14}$。参见 [逐个物理平方](../results/rr_all3_check.json)。[rr_all3.py](../src/rr_all3.py) 的 kernel 与 measurement 分开，事件级核须按相同对称约定使用。

## 2. 任意多项式的维数角投影

[实现](../src/cdr_phase.py) 适用 $n=4,5$。一次有标号无序对已含两个方向。记
$$
 x=x_i,\ y=x_j,\ g=zxy,\ M=q-p_i-p_j,\ m=M^2,\ A=x-g,\ B=y-g,\
 U=2h+1,\ T=(n-3)h .
$$
外测度是 $b_h(z)(xy)^{2h}dxdy/2$。四体剩余因子为 $m^{h-1}$。五体从剩余三腿中先取任意一条 p，$w=2M\cdot p/m$，剩余因子为 $m^{2h-1} w^{2h-1}(1-w)^{h-1}dw$。因此把 $m^{T-1}\mathrm B(2h,h)^{n-4}$ 提出后只剩单位平均。

[四维分解](phase_mom3.md) 中末次二体衰变的配对递归改为除以 $D-3+2j$，其中 $2j$ 是当前尚未收缩的矢量数。取 $X=s_{ip},Y=s_{jp},Z=gm/(AB)$。五体的第二次球面平均用到
$$
 \frac{\langle X^aY^b\rangle}{(w A)^a(w B)^b}
 =\sum_{k=0}^{\min(a,b)}
  \frac{(-1)^k{a\choose k}{b\choose k} k! (h)_{a+b-k}}{(2h)_{a+b}}Z^k.
$$
证明可用 $M$ 静系的两单位方向 $n_i,n_j$，取 $u_a=(1-n_a\cdot n)/2$。以球面方向 n 作平均，$\langle(1-t u_i-s u_j)^{-2h}\rangle=(1-t-s+Zts)^{-h}$。把 $t n_i+s n_j$ 当作极轴，对极角作一次 Beta 积分即得，比较系数完成证明。$w^d$ 的矩为 $(2h)_d/(3h)_d$。因此所得仍为四元多项式。

对单项 $g^a A^b B^c m^d$，记 $l=U+a+b$，$j=U+T+a+c+d+k$。用 $y=(1-x)v/(1-zx)$ 及 $A=x(1-z+zm)/(1-zx)$，两个 Euler 积分给
$$
 \frac{b_h(z)\,\mathrm B(2h,h)^{n-4}}{2}
 \sum_{k=0}^b {b\choose k} z^{a+k}(1-z)^{b-k}
 \mathrm B(U+a+c,T+d+k)\mathrm B(l,j)\,
 {}_2F_1(l,l;l+j;z).
$$
再提出 $\mathrm B(U,T)\mathrm B(U,U+T)$。记录行 $(e,L,R,c_*)$ 代表余下的 $c_* z^e {}_2F_1(U+L,U+L;2U+T+R;z)$。在 $0<z<1$ 实支由原点正实展开确定。

## 3. CDR 有序级数与外推界限

每条原始图的传播子 $1/s_I$ 都换成 $G_J(s_I)=\sum_{j=0}^{J-1}(1-s_I)^j$。固定 J 时失去 Ward 消去，故包含协变切割与鬼项的整套定义必须固定。记上式投影乘 $\mathcal N_5$ 后九列的和为 $R_J(h,z)$，列间先用相同颜色和电荷约定。存在严格起始域
$$
 R(h,z)=R_1+\sum_{j\ge0}(R_{2^{j+1}}-R_{2^j}),\qquad \Re h>6 .
$$
理由是树图每个乘积至多六个传播子，$s_I$ 为正的成对质量之和，分子在相空间上有界。用 $e^{-Js}\le C_\delta (Js)^{-\delta}$，每项余量至多是常数乘 $J^{-\delta}\sum s_{ab}^{-6-\delta}$。取 $6+\delta<\Re h$。所测对自身的负幂只减去能量幂。未测对在反冲系内服从质量 m 乘 Dirichlet$(h,h,h)$ 的边缘分布。一个测量腿和一个未测腿的质量为 $Aw u_i$ 或 $Bw u_j$，其中 $u_i$ 为 Beta$(h,h)$。在内角紧集上 $A\ge (1-z)x$，$B\ge (1-z)y$。逐项均可积。维数复化后实 Gram 测度的绝对值由对应实部维数控制，故在该半平面的紧集上局部一致收敛。这一粗界不要求在 $h=1$ 对单图取绝对值。

**如何定义从起始域到 $\epsilon=0$ 的续解。** 固定内角。五个外腿的十个成对质量满足 $\sum s_{ij}=1$，另有一次角测量。Gram 表示的可变维数依赖为行列式的 $(D-6)/2$ 次幂、Gamma 常数及迹的有限多项式。质量域为实半代数紧集。可在内点解掉一条不变量，例如用 $x_i,x_j,g$ 及分拆变量，令 $g=z x_i x_j$。边界零集和所有分母同时作实代数奇点消解后，每个图在每张图册上只有有限个 $t^{a+b h}$ 型单项式幂乘平滑系数，a,b 均实。积分坐标在 0 处作 Taylor 减除可任意延拓，所有可能极点在实轴。这里使用解消定理的存在性，未显式生成图册。一个极点的阶数保守地不超过 8，即有标号角切割后的实积分维数，$h=1$ 附近归一化常数无额外极点。

因此可选 $h_*=7+i$，令 $w=(h-h_*)/(h-\bar h_*)$。上半平面映为单位圆盘，$h(w)=(h_*-w\bar h_*)/(1-w)$。系数 $a_k=\lim_{J\to\infty}[w^k] R_J(h(w),z)$ 在前述起始域里定义。$\sum a_k w^k$ 在整个开圆盘给出唯一续解。再令 $h=1+i\tau$，以 $\epsilon=-i\tau$ 依次取
$$
 r_j=\lim_{\tau\downarrow0}\epsilon^{-j}
 \left(\sum_{k\ge0}a_k w^k-\sum_{p=-8}^{j-1} r_p \epsilon^p\right).
$$
必须先对固定上半平面点完成级数。不能将 $J=1,2$ 的四维数值直接外推。此法给出数学延拓处方，靠近边界会极度低效。尚未由它算出完整 RR 的 $r_{-4},\ldots,r_0$，也未据此验证全部低阶极点相消。

## 4. 已实际计算的系数

$J=1$ 的多项式次数不超过四，Dirac 迹及顶点的显式 D 次数不超过四。用上述 Beta 平移，角投影表有共同分母
$$
 (2h+1)(2h+3)(3h)_4 (6h+2)_8.
$$
两次角平均中的 $(2h)_{a+b}$ 由径向矩分子消掉。第一次外 Beta 平移的 $(U+T)_j$ 又由第二个消掉。分母次数 14，平移前后在 $h\to\infty$ 的单位平均有界，所以表的分子次数至多 18。[有理重构](../src/cdr_project5.py) 用 $h=1,\ldots,19$，另以 $5/4,11/9,21$ 三个留点逐行**精确**核对。文件为 results/cdr_proj_{g,i,q,s}5.json。$J=2$ 已在 $D=4,16$ 逐列算出10个测量对之和，后者落在上述绝对收敛起始域。两个文件用相同的行索引，但系数直接存有理数分子、分母。所有表均未乘 norm()。

[独立六维求积](../src/cdr_direct5.py) 直接产生方向和两级 boost，不作张量平均，不把测量腿以外的标号作全排列。$z=0.1,0.5,0.9$ 的 27 项结果见 [原始 scramble](../results/cdr_direct_iqsg.json)。12 组各 $2^{14}$ 点，最大偏差 2.51 个统计标准误以内。另用 [独立 Laplace 矩](cdrq5.md) 验证包容和、角矩与 $2\int zE$ 恒等式。六维求积共享分子和分母输入，角积分与振幅测试的独立性不可混淆。

~~~bash
python src/rr_all3_check.py
python src/cdr_project5.py q i s g
python src/cdr_direct5.py
python src/cdr_second5.py
python src/cdr_second5.py 16 2
~~~
