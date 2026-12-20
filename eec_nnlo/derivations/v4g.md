# 非 singlet 四体 RV 的 $q\bar qgg$ 裸干涉与单尺度支路

## 1. 交付对象和归一化

[原始表](../results/v4g_kernel.json.gz) 覆盖电磁流接在初级开放线上的一圈与树干涉。取 $1=q,2=\bar q,3=g(k),4=g(l)$，$P=k+l,\ r=k-l,\ f=P^2$，$s_{ij}=2p_i\cdot p_j$，$Q=\mu=1$。内线 Feynman 规范，CDR，$D=4-2\epsilon$，$\mathrm{tr}\,\mathbf 1=4$。无质量外腿自能和无尺度蝌蚪按维数正则置零。电磁流接在闭圈上的 singlet 图另计。

记 $L$ 为圈动量。每行给颜色、外部分母掩码串、圈分母掩码串、分子。位 $2^{i-1}$ 对应 $p_i$，$P_m$ 是掩码选中的动量之和，$P_0=0$。外分母为 $P_m^2$，圈分母为 $(L+P_m)^2+i0$，重复项保留重数。一个分子项 `[p,q,u,e12,e13,e14,e23,e24,e34,e0,e1,e2,e3,e4]` 表示
$$
\frac{p}{q}D^u\prod_{i<j}s_{ij}^{e_{ij}}(L^2)^{e_0}
\prod_i(2L\cdot p_i)^{e_i}.
$$
所有分子乘文件顶层的 `multiplier`，即 $-1/512$。将结果除相应分母后求和记为 $H_c(L)$。颜色依次为
$$
(\mathrm{FFF},\mathrm{FFA},\mathrm{FAA},\mathrm{FAf})
=(C_F^3,C_F^2 C_A,C_F C_A^2,C_F C_A T_F n_f).
$$
$C_F^2 T_F n_f$ 和 $C_F(T_F n_f)^2$ 在这一裸通道无项。四体树的耦合重整化在反项中另算。

令 $x_i=2q\cdot p_i,\ h=(D-2)/2,\ a=\alpha_s/(2\pi)$。按 [CDR 相空间约定](cdr_phase.md)，$d\Pi_4=(2\pi/\Phi_2)^2d\Phi_4/\Phi_2$。提取 Born 电荷和与 $a^3$ 后，本通道对开区间 $d\Sigma/dz$ 的裸贡献为
$$
\frac{e^{3\gamma_E\epsilon}\Gamma^2(1-\epsilon)}
 {h\Gamma^2(2-2\epsilon)}
\int d\Pi_4\,\sum_{i<j}\frac{x_ix_j}{2}
\delta\left(z-\frac{s_{ij}}{x_ix_j}\right)
\sum_c c\,\operatorname{Re}\int \frac{d^D L}{i\pi^{D/2}}H_c(L).
$$
六个无序实测对各出现一次。表内已有干涉 2、相同胶子的 $1/2!$、耦合换算 $1/8$ 和固定的 Born 自旋分母 $1/4$。外面的 $1/h$ 将此分母恢复为 $1/[2(D-2)]$。没有 $\beta_0$ 反项，也未与 RR、VV 做红外消去。保留整个 $D$ 多项式和因果处方，未先截断 $\epsilon$ 展开。

## 2. 开线与胶子圈的构造

[生成器](../src/v4g_tree.py) 用开放线上从 1 到 2 的色词。对子词作所有有序二分、三分，设二分子流为 $(X,p),(Y,q')$，三分多一个 $(Z,t)$。对新流除以总动量平方前，分子为
$$
\begin{aligned}
G_2={}&-(p-q')\,X\cdot Y-Y(p+2q')\cdot X+X(2p+q')\cdot Y,\\
G_3={}&2Y\,X\cdot Z-X\,Y\cdot Z-Z\,X\cdot Y.
\end{aligned}
$$
这一步保留完整三、四胶子顶角。开放线插入各流与一个光子，光子位置全部求和。每段费米传播子的分子取 $\gamma\cdot p$，其动量在光子左侧用已发射的动量加 $p_1$，右侧用余下的动量加 $p_2$ 再取负号。树级两种色序共有 18 个洛伦兹单项。对 34 色序，若 $J$ 为离壳胶子初级流，三胶子支路为 $-J^\rho V_{\rho\mu\nu}/f$，其中
$$
V_{\rho\mu\nu}=g_{\mu\nu}r_\rho+g_{\nu\rho}(k+2l)_\mu-g_{\rho\mu}(2k+l)_\nu .
$$

再加两个标记胶子，动量 $K,-K$，同色同洛伦兹指标，缝合并补上 $1/(K^2+i0)$。相对于树，在开放线多两个夸胶顶角与两个费米传播子给 $i^4=1$，缝合的胶子传播子 $-ig$ 乘圈测度换算的 $i$ 后给 $+g$。更换为胶子分支的相对符号已在 $G_2,G_3$ 中。

- 混合圈在开放线上沿连续的一段费米传播子行进。左端接出的第一根圈胶子是唯一的，切此边使 $K$ 单独占一条直接接到开放线的支路，$-K$ 必在它右边的某条支路内。反向缝合一一还原，无需再除圈长。该选择同时允许光子落在圈上的费米段内。
- 纯胶子圈只能处于单条辐射支路内部。若支路未同时带走 3 和 4，圈只修正单条在壳外腿或是蝌蚪，均无尺度。对含 $n$ 条圈边的非零图，树展开遍历每个切口及两种标记方向，权重 $1/(2n)$。这是对带标记的切边求和消去标记，图的对称因子自动保留。两条相同内胶子的泡有边交换自同构，权重为 $1/2$。三角、泡及带四胶子顶角的两边圈均按同一规则处理。

平移 $K$ 使圈掩码从 0 起沿环单调增加，这等于从带入射光子支路的相邻边出发。在积分前保留两种外胶子排列。混合支路有 618 个洛伦兹单项，纯胶子支路连同切边与方向有 3888 个。标准算法在进入 Dirac 迹前合并同一张量的符号和色迹，纯胶子部分剩 314 个。`--uncombined` 可关闭这一步。这些数是展开项数。

## 3. 闭夸克圈、鬼圈与符号

[闭圈生成器](../src/v4g_closed.py) 采用 $B=L+l,\ A=L+P$。取出 $[t^3,t^4]$ 及各自的 $T_F n_f$ 或 $C_A$。三角的圈分母依次为 $L^2 B^2 A^2$，外分母 $f$。夸克和鬼的张量分子分别是
$$
\begin{aligned}
N_q^{\rho\mu\nu}&=\mathrm{tr}[\gamma^\rho(\gamma\cdot A)
\gamma^\mu(\gamma\cdot B)\gamma^\nu(\gamma\cdot L)],\\
N_c^{\rho\mu\nu}&=\tfrac12(L^\rho A^\mu B^\nu+A^\rho B^\mu L^\nu).
\end{aligned}
$$
均接在 $J_\rho$ 上。相同圈向下费米箭头的传播子动量是 $-A,-B,-L$，三次负号与闭线负号抵消。反向费米迹配合色迹给 $T_F[t^3,t^4]$。鬼顶角取反鬼动量，两个方向分别给上式的两项，伴随表示三生成元迹给每项 $C_A/2$。

自能泡分母为 $L^2 A^2 f^2$。把树中的 $-V_{\sigma\mu\nu}$ 接到下列张量的 $\sigma$ 端，$\rho$ 端接 $J$，
$$
N_q^{\rho\sigma}=-\mathrm{tr}[\gamma^\rho(\gamma\cdot A)\gamma^\sigma(\gamma\cdot L)],
\qquad N_c^{\rho\sigma}=-L^\rho A^\sigma .
$$
两条传播子动量的负号相消，留闭圈负号。鬼泡在 $L\mapsto-L-P$ 下的交换式给同样的积分。闭夸克圈 48 项，鬼圈 10 项。两种贡献都用外部交换子色迹，故费米圈这里只贡献 $\mathrm{FAf}$。

## 4. 投影和色迹

用 $-g$ 求光子及胶子 4 的极化和。胶子 3 用
$$
-g_{\mu\nu}+\frac{2(k_\mu l_\nu+l_\mu k_\nu)}{f}.
$$
此时 3 物理，完整的树以及积分后的一圈振幅均满足 4 的 Ward 恒等式，故可对 4 用 $-g$。这一论据只对完整振幅成立。尤其单独的三胶子支路保留依赖 4 纵向收缩的项。虚鬼圈已计入，实末态不用另加外鬼。若两条外胶子都直接用 $-g$ 则需处理外鬼。

在 [迹程序](../src/v4g_trace.py) 中，开放色词与逆序树色词拼接成六个字母的迹。以直线连相同字母，记相交的弦对数为 $n$。用
$\sum_a t^a X t^a=(\mathrm{tr}(X)\mathbf1-X/N_c)/2$
递归得到除 $N_c$ 后的三项系数
$$
\frac14(4,-2n,b_n),\qquad (b_0,b_1,b_2,b_3)=(0,0,1,2).
$$
闭圈交换子与两树色词的归一化迹分别为 $\pm C_F C_A/2$。Dirac 迹先以 Clifford 代数消去最短的一对重复指标，其余纯向量迹用带符号的两两配对递推。每个内积采用两倍点积。设收缩后内积数为 $m$，三项极化投影共通分母 $f$，$-g$ 项乘 $2^{4-m}f$，两个纵向项各乘 $-2^{5-m}$。总系数由下式给出
$$
-\frac{2}{2!\,4\cdot 8}\frac14\frac{4}{2^4}=-\frac1{512}.
$$
第一个负号来自三个极化度规，后面两个因子分别是色迹公因子和 Dirac 迹归一化。

[统计](../results/v4g_stats.json) 共 1302 行、1375824 个有理单项式。按颜色计为 276、518、478、30 行，按圈边数 $2,3,4,5$ 计为 181、531、400、190 行。每项齐次次数等于外分母数加圈边数再减 3，圈动量秩不超过圈边数。

## 5. $s_{34}$ 单尺度支路的完整圈积分

这里选全部圈掩码最大值为 12 的行。它们包括离壳胶子真空极化、三胶子顶角的泡和三角修正。按上面的外极化约定，记 $X$ 为 3 的极化，$Z$ 为树侧 4 的有效矢量。$X\cdot k=X\cdot l=Z\cdot l=J\cdot P=0$。末式来自初级线上两个插入次序求和。定义
$$
 W=\frac{J\cdot r\,X\cdot Z}{f},\qquad
 Y=-\frac{2 J\cdot X\, k\cdot Z}{f}.
$$
只剩这两个张量，因为除 $J,X,Z$ 外，积分后只有 $k,l$ 两个独立四矢量。树的交换子项是 $-W-Y$。以 $e^2=-1,\ e\cdot k=e\cdot l=0$，分别代入 $(J,X,Z)=(r,e,e),(e,e,l)$，得到 $(W,Y)=(1,0),(0,1)$。第二项测量 4 上的纵向结构。

[支路程序](../src/v4g_branch.py) 令 $f=1$ 求有理系数。在 $L^2=(L+P)^2=0$ 的两体割上，设 $x=-2L\cdot l$，于是 $2L\cdot k=-(1-x)$。垂直 $k,l$ 的角平均给 $\langle(e\cdot L)^2\rangle=x(1-x)/(D-2)$，奇次为零。原分子最高三次。余下角平均为
$$
\langle x^m(1-x)^n\rangle=\frac{(h)_m(h)_n}{(2h)_{m+n}}.
$$
这里允许 $m$ 或 $n$ 为 $-1$，先取 $\operatorname{Re} D>4$ 再亚纯延拓。一个单尺度无质量积分的非整数幂由量纲固定，泡与三角除去张量后的标度同为 $(-f-i0)^{-\epsilon}$。对非整数 $D$，取割与标量泡取割的比值即可恢复该标量系数。切不到的单传播子与外腿无尺度泡均为零，裸图中没有额外局域反项。这样避免先取四维割丢失有理部分。

记 $T_W,T_Y$ 为分别让 $-[t^3,t^4]W,-[t^3,t^4]Y$ 与完整树作干涉、按表的归一化剥掉 $C_F C_A$ 后的函数。两项均已包括干涉 2、$1/2!$ 和表内耦合、自旋因子。令
$$
 I_2(f)=(-f-i0)^{-\epsilon}
 \frac{\Gamma(\epsilon)\Gamma^2(1-\epsilon)}{\Gamma(2-2\epsilon)}.
$$
本支路的圈积分结果为
$$
\begin{aligned}
\mathrm{FAA}:\quad &
 I_2(f)\left[\frac{D^2+D-11}{2(D-4)(D-1)}T_W
 +\frac{3D-8}{4(D-4)}T_Y\right],\\
\mathrm{FAf}:\quad &
 I_2(f)\frac{2(D-4)}{(D-2)(D-1)}T_W.
\end{aligned}
$$
取实部时 $(-f-i0)^{-\epsilon}\mapsto f^{-\epsilon}\cos(\pi\epsilon)$。在 [分项系数](../results/v4g_branch.json) 中，R、Y 分别乘 $T_W,T_Y$。胶子加鬼的泡对二者均为 $(3D-2)/(2(D-1))$，夸克泡为 $-2(D-2)/(D-1)$。夸克三角的两个系数分别是 $2D(D-3)/[(D-2)(D-1)]$ 和 $2(D-2)/(D-1)$。后者与夸克泡严格抵消，恢复 [ca3](ca3.md) 的横向结果。胶子加鬼这一支路单独保留纵向项，须与混合圈相加。

[外线求值器](../src/v4g_spin.py) 的 `spin(kin,D)` 返回 $(T_W,T_Y)$，`factors(kin,D)` 返回以上两项除以 $I_2(f)$ 的有理函数。`kin` 依次是 $s_{12},s_{13},s_{14},s_{23},s_{24},s_{34}$。可用符号 $D$ 或有理数，$D=4$ 的极点要先展开。它用独立的 Dirac 收缩递推。对 [ca3](ca3.md) 的定义，$T_W=-(L_1-L_2)/64$。在该递推中，三胶子顶角与 $E_{\mu\nu}=g_{\mu\nu}-2l_\mu k_\nu/f$ 的收缩为 $(D-3)r_\rho$。对 $T_Y$，将树的 4 用 $k$ 代入，再投影 3；此时两树色序之差中的三胶子项给 $J^\perp$，加上两序直接辐射之差即可。

## 6. 实际复算及校验

从项目根目录运行，以下两次大表生成的解压内容一致。

```bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1
python src/v4g_kernel.py
python src/v4g_kernel.py --uncombined
python src/v4g_branch.py
python tests/v4g_exact.py
```

[精确检查](../tests/v4g_exact.py) 对大表所有行验证齐次性、圈秩、掩码与摘要。再选三组有理 $s_{ij}$，保持 $D$ 为符号，从归档表的实测 $s_{34}$ 支路直接做泡割。具体地，$v_i=2L\cdot p_i,\ i=1,2$ 的条件均值与协方差为
$$
\begin{aligned}
\bar v_i&=-x s_{i3}-(1-x)s_{i4},\\
\langle (v_i-\bar v_i)(v_j-\bar v_j)\rangle
&=-2x(1-x)f\left(s_{ij}-\frac{s_{i3}s_{j4}+s_{i4}s_{j3}}f\right)/(D-2).
\end{aligned}
$$
这里 $s_{ii}=0$，$x=-2L\cdot l/f$。按此角平均和 beta 矩从大表计算两种颜色，再与 `factors` 对比。[三组结果](../results/v4g_exact.json) 的差均为有理恒等零。`tree` 是 $T_W$，`TV` 是 $T_W+T_Y$。这项测试复用标量两体割公式，未复用大表的 Dirac 消元算法。

生成初版时遇到两处符号与规范检查问题。第一处是对闭圈取反传播子方向后漏掉三角分子的负号。若把 `v4g_closed.py` 的三角符号取反，会导致 $D=4$ 下费米支路非零的泡留数，并使 `closed_over_W` 恒等式失败。第二处是在 $-g$ 求和下把泡单项与 $T_W$ 比较；该项应与 $T_W+T_Y$ 比较。上述测试同时覆盖两处。全图的物理树双切和指定点圈积分另见 [树割检查](../src/v4test_cuts.py) 及 [圈积分归约](v4q.md)。

上述单尺度系数还要参加四体相空间投影。混合圈含多尺度盒及五边形，整张表只给出这部分的精确被积式。在没有完成所有通道的相空间积分和红外消去前，不能单独把本表或单尺度支路当作有限的 NNLO EEC 系数。

## 7. 单尺度支路的 PP 实测对

在本节中局部记 $(a,b,c,d,h_4,f)=(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$，$a$ 仅表示不变量。设 $B=b+c,\ G=d+h_4,\ U=B+f,\ V=G+f$。[自旋多项式](../results/v4g_spin.json) 给出三个分子 $P,Q,S$ 及公共分母 $M=b h_4 f^2 U^2 V^2$。记 $\pi$ 同时交换 $b,c$ 和 $d,h_4$，则
$$
 T_W=P/M+\pi(P/M),\qquad T_Y=Q/M+\pi(S/M).
$$
用 [独立多项式实现](../src/v4g_reduced.py) 从上节的两组外线迹导出。每个多项式记录的前两项是有理系数的分子和分母，余项是 `args` 顺序的幂。在 PP 或对四条外腿作完整实测求和并积分后，可将两项换成 $2P/M,(Q+S)/M$，因为交换未改变对应的测量。

**角平均。** 在 $P=k+l$ 的静系，令 $X=b/B,\ Z=h_4/G,\ R=1-af/(BG),\ t=(D-2)/2$。$X$ 服从 $\mathrm{Beta}(t,t)$。固定 $X$ 时
$$
 Z=R+(1-2R)X+2\sqrt{R(1-R)X(1-X)}\,v,
 \qquad \langle v\rangle=0,\quad\langle v^2\rangle=1/(2t).
$$
把分子代入 $b=BX,\ h_4=GZ$。除 $XZ$ 后的矩只需以下各项及其交换。令 $A=(2t-1)/(t-1)$，有
$$
\begin{aligned}
 \langle X\rangle&=1/2,\qquad
 \langle X^2\rangle=\frac{t+1}{2(2t+1)},\qquad
 \langle XZ\rangle=\frac{t+1-R}{2(2t+1)},\\
 \langle1/X\rangle&=A,\qquad
 \langle Z/X\rangle=A R+1-2R,\\
 \langle Z^2/X\rangle&=A R^2+\frac12-2R^2+R(1-R)/t,\\
 \left\langle\frac1{XZ}\right\rangle&=2A\,{}_2F_1(1,1;t;1-R).
\end{aligned}
$$
最后一式先在 $t>1$ 用恒等式 $(XZ)^{-1}=(2t-1)(2t-2)\int_0^\infty dp\,dq\,(1+pX+qZ)^{-2t}$。球平均把被积函数换成 $(1+p+q+Rpq)^{-t}$，见 [角矩](cdr_phase.md)。积去 $q$ 后令 $p=v/(1-v)$ 即得。再作亚纯延拓。

[角平均表](../results/v4g_pp.json) 对每个自旋结构按顺序存三个多项式 $(R_0,P_0,H_0)$，规定
$$
\langle T\rangle=
 \frac{R_0}{(D-1)(BG)^2 f U^2 V^2}
 +\frac{(D-2)A P_0}{(BG)^2 f UV}
 +\frac{H_0}{f^2 UV}\mathcal H,\quad
 \mathcal H=A[R\,{}_2F_1(1,1;t;1-R)-1].
$$
$W$ 的 $P_0$ 恒为零，$Y$ 的 $P_0$ 非零。这一额外的共线极点来自 4 的纵向结构，不能在独立支路上假设消去。利用 Gauss 邻接关系与 Euler 积分可得
$$
\begin{aligned}
\mathcal H
&=-\frac{(2t-1)(1-R)}{t}{}_2F_1(1,1;t+1;1-R) \\
&=-(1-2\epsilon)\int_0^1 \frac{(1-R)u^{-\epsilon}\,du}{R+(1-R)u}
=(1-2\epsilon)\sum_{j\ge0}\epsilon^j
\operatorname{Li}_{j+1}\!\left(-\frac{1-R}{R}\right).
\end{aligned}
$$
在 $R>0$ 取实支。对 PP 有 $(1-R)/R=zf/(1-z)$。在 $f\to0$ 时，记 $F=4a(a+B+G)+(D-2)(B+G)^2-4BG$，则
$$
 \lim f\langle (T_W,T_Y)\rangle=\frac{F}{16(D-1)BG}
 \left(D^2-2D+4,\ \frac{D^3-4D^2+4D+8}{D-4}\right).
$$
[检查](../tests/v4g_pp_check.py) 用多项式除法核对这一极限，并对三组有理点比较未投影的自旋函数，$D$ 保持符号。在 $D=14$ 的两组点用 $72\times72$ Gauss–Jacobi 对原始分式双角积分，最大 $|\Delta|/(1+|\mathrm{ref}|)$ 为 $6.95\times10^{-13}$。额外核验 $D=4$ 时 $\langle T_W\rangle=-3\langle H\rangle_{PP}/2$，$H$ 为 [ca3](ca3.md) 使用的单色序四维核。

**实测投影。** [数值程序](../src/v4g_pp_integral.py) 用 $m=f,\ r=1-m,\ x=rs,\ y=r(1-s)/(1-zx)$，$m,s\in(0,1)$。令 $a=zxy,\ B=x-a,\ G=y-a$。表的 W、Y 两列分别表示
$$
 J_T=\frac{e^{3\gamma_E\epsilon}\Gamma^2(1-\epsilon)\Gamma(1+\epsilon)\cos(\pi\epsilon)}
 {(1-\epsilon)\Gamma^2(2-2\epsilon)[z(1-z)]^\epsilon}
 \int_0^1\frac{dm}{m^{1+2\epsilon}}\int_0^1 ds\,
 \frac{r(xy)^{2-2\epsilon}}{2(1-zx)}\,m\langle T\rangle.
$$
先乘 $\epsilon$ 消去上式角矩的 $A$ 极点。再用 $m=0$ 处的值减除，局部项为该值乘 $-1/(2\epsilon)$。剩下的 $m$ 积分逐阶展开。端点控制可由 $BG=xy(1-z+zm)$ 直接看出。能量权重抵消 $B,G$ 的负幂。若 $m,s$ 同趋零，则 $U$ 与 $m+s$ 同阶，$V$ 有正下界，$R_0,P_0,H_0$ 的单项式在 $(a,B,f)$ 中的总次数至少为 3、2、1，且 $H_0$ 项多出 $(BG)^2$。因此消除 $(BG)^2$ 分母后的有理核至多为 $O(m+s)$，其一次 $m$ 导数有界。在 $s\to1$ 的相应角点交换 $B,G$ 即得同样的界，逐阶产生的端点对数可积。实际程序保留完整 $R_0,P_0,H_0$，对两个变量各以 $v\mapsto v^4/(v^4+(1-v)^4)$ 变换后用 Gauss–Legendre。数值程序将结果展开到 $J_T$ 的 $\epsilon^2$ 项。最后按第 5 节乘两个有理系数，并为标量泡补回 $1/\epsilon$。

[九点结果](../results/v4g_pp_integral.json) 的 W、Y 从 $\epsilon^{-2}$ 到 $\epsilon^2$，FAA、FAf 从 $\epsilon^{-4}$ 到常数。在 $z=1/2$，PP 的 FAA 为
$$
 -\frac{0.02961027786557}{\epsilon^4}
 -\frac{0.29530505630077}{\epsilon^3}
 -\frac{1.32732528403879}{\epsilon^2}
 -\frac{3.46262739393760}{\epsilon}
 -5.37434373271+O(\epsilon).
$$
第一个系数也等于 $-A_{PP}/8$，其中 $A_{PP}$ 为除去 $C_F$ 的三体初级对系数。九点中 FAA 有限项在每轴 72、96 点之间的最大绝对变化 $5.92\times10^{-7}$ 出现在 $z=0.99$。FAf 的极点和常数与已有 PP 解析式的最大绝对差为 $3.81\times10^{-12}$。网格变化和实测差均不构成严格误差界。这里是单尺度支路的 PP 投影，与同一支路的六对总值重复，不能相加。

本节实际运行的命令为

```bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1
python src/v4g_reduced.py
python src/v4g_pp.py
python tests/v4g_pp_check.py
python src/v4g_pp_integral.py
```
