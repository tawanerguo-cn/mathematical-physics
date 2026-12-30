# 用快度差直接提取五体双实的背对背高重极

这里取 \(y=1-z,\ L=\log y,\ b=-\epsilon,\ h=1+b\)。归一化为 \(a^3\) 和 \(dz\) 的开角密度。只讨论双实切口的斜率 3，即在一般 b 下先提出 \(y^{3b}\)。本页计算两个最高显式对数的系数，包含首幂 \(y^{-1}\) 和次幂 \(y^0\)。尚未乘 \(y^{3b}\) 的 Taylor 展开，也没有把同一角度下别的斜率归进来。

|颜色|首幂 \(L^3\) 的 \(b^{-2},b^{-1}\)|次幂 \(L^3\) 的 \(b^{-2},b^{-1}\)|首幂 \(L^2\) 的 \(b^{-3},b^{-2}\)|次幂 \(L^2\) 的 \(b^{-3},b^{-2}\)|
|---|---|---|---|---|
|FFF| \(-2,0\) | \(-2,-35/12\) | \(4,-9\) | \(-4,-203/8\) |
|FFA| \(0,0\) | \(-3/2,-5\) | \(3,-11/2\) | \(51/4,76/3\) |
|FAA| \(0,0\) | \(-1/2,-5/16\) | \(0,0\) | \(21/4,-19/32\) |
|FFf| \(0,0\) | \(0,0\) | \(0,2\) | \(0,-2/3\) |
|FAf| \(0,0\) | \(0,0\) | \(0,0\) | \(0,2\) |
|Fff、S| \(0,0\) | \(0,0\) | \(0,0\) | \(0,0\) |

[四重极表](../results/v20backrad.json)还给出 \(L^3\) 完整 b 函数相对共同因子的有理系数。[三重极表](../results/v20backrad_two.json)记录 \(L^2\) 的上述两层。求物理有限项时，该表的次幂贡献为
\[
 [L^5]=\frac{3^2}{2}c_{3,-2}+\frac{3^3}{6}c_{2,-3},\qquad
 [L^4]=3c_{3,-1}+\frac{3^2}{2}c_{2,-2}
\]
中立刻可得的两项。此处 \(c_{j,l}=[b^lL^j]\)，其它显式对数次数以及其它切口还会另有贡献。

## 1　四条间隔的独立极点

按[高斯公式](v15gauss.md)先把两个参考腿固定成测量腿。下文为方便把它们标为 0 和 4，未测量腿按快度标为 1、2、3。以横动量 \(k_i=v_i y_i\)，\(v_i,u_i=k_i^2/v_i\) 为两纵分量。令
\[
 k_i=\kappa\xi_i n_i,\quad |n_i|=1,\quad \sum_i\xi_i=1,\quad
 v_i=\kappa\xi_i/q_i,\qquad u_i=\kappa\xi_i q_i.
\]
对 \(q_1<q_2<q_3\) 排序，遍历六个排列。新变量
\[
 d=(\kappa/q_1,q_1/q_2,q_2/q_3,\kappa q_3),
 \quad \kappa^2=\prod d_\ell,\quad
 K=\sum_i \xi_i n_i,\quad V=\sum_i v_i,\quad U=\sum_i u_i
\]
满足
\[
 y=\kappa^2 K^2/[(1+V)(1+U)],\quad
 \Sigma=(1+V)(1+U)-\kappa^2 K^2 .
\]
内侧两条间隔在 \((0,1)\)，外侧两条在 \((0,\infty)\)。用 \(P_i=\prod_{\ell<i}d_\ell,\ Q_j=\prod_{\ell\ge j}d_\ell\)。未归一化边为
\[
 s_{04}=1,\quad s_{0j}=\xi_j Q_j,\quad s_{i4}=\xi_i P_i,\quad
 s_{ij}=\xi_i\xi_j P_iQ_j
       \left|n_j-\Big(\prod_{\ell=i}^{j-1}d_\ell\Big)n_i\right|^2 .
\]
各子集质量的最小单项就是最左与最右指标的 \(P_iQ_j\)。

设 \(\mathcal R\) 为表内的未归一化有理权。总齐次度 \(-2\)，乘 \(z^{5h}\) 后 Mellin 矩中不再有 \(\Sigma\)。明确地，
\[
 \int_0^1 y^\alpha z^{5h}E(z)\,dy=
 \frac{2e^{-3\gamma b}}{h\Gamma(h)^3}
 \sum_{\rm ord}\int \prod_{\ell=0}^3 d_\ell^{3h+\alpha}d\log d_\ell
 \int_{\Delta_2}\prod_i\xi_i^{2h-1}d^2\xi\,d\Omega\
 |K|^{2\alpha}[(1+V)(1+U)]^{1-5h-\alpha}\mathcal R.            \tag{1}
\]
\(d\Omega\) 是三个方向的归一角平均。径向换元
\(\prod_i d\log v_i\,d\log k_i^2=4\prod_\ell d\log d_\ell\prod_i d\log\xi_i\,\delta(1-\sum\xi_i)\) 给出此常数。取
\(\alpha=k-3h+\delta\)，\(k=3,2\) 分别给首幂和次幂，末项两因子指数为 \(-k-1-2b-\delta\)。

### 平衡点不会多出同斜率的极

先固定一般且充分大的实 b。同一 \(K=0\) 平衡面可能与角分母零集相交。将 \((\xi_i,\xi_i n_i)\) 当作 \(2h+1\) 维的三个零质量向量，总动量为 \((1,K)\)。在 \(|K|<1/2\) 到总静系，再把总质量归一，记静系变量为 \(\bar\xi_i,\bar n_i\)。精确关系为
\[
 \xi_i=\bar\xi_i(1+K\cdot\bar n_i),\qquad
 \xi_i\xi_j(1-n_i\cdot n_j)
  =(1-K^2)\bar\xi_i\bar\xi_j(1-\bar n_i\cdot\bar n_j).
\]
原 \(\xi_i^{2h-1}d\xi_i\) 比零质量壳测度多一份 \(\xi_i\)。引出 \(d^{2h}K\) 后，静系三体测度的总缩放为 \((1-K^2)^{2h-2}\)，再乘 \(\prod\xi_i\)。非整数维时可以对三个向量的 Gram 密度作同样代换。另一种验证是固定 K 方向，纵向一维的壳测度为 \(dk_\parallel/(2k^0)\)，横向正交分量不变，直接作一维纵向 boost 即得。

每条旁观边的角括号为 \((1-r)^2+2r(1-n_i\cdot n_j)\)，\(0\le r\le1\)。上式说明在 K 的固定小邻域中作任意阶 Taylor，软边与共线边的幂次均不恶化。球面平均后只剩 \(K^2\) 的整数幂。这一端只产生 \(\alpha+h+j=0\) 的简单极点，与 \(\delta=0\) 在一般 b 下分离。

为说明其它端点的控制，写 \(V=d_0 F,\ U=d_3 G\)，其中 \(F=\xi_1+d_1\xi_2+d_1d_2\xi_3,\ G=\xi_3+d_2\xi_2+d_1d_2\xi_1\)。Cauchy 不等式给 \(FG\ge d_1d_2\)。在 \(\Re\alpha\) 从 0 向左移动、\(\Re(3h+\alpha)>C\) 的部分，C 取足以覆盖固定传播子次数的常数。先以 \(d_0F,d_3G\) 积分，利用 \((d_1d_2/(FG))^{\Re(3h+\alpha)-C}\le1\) 即可控制大尺度。剩余的 \(F^{-1},G^{-1}\) 可用 \(\xi_1^{-1},\xi_3^{-1}\) 估计。在 \(\Re(3h+\alpha)\) 有界时只需对 \(d_i=0\) 作固定阶 Taylor 减项。提出各质量最小单项后，其单位在实小立方体下界为最外边的分数因子乘 \(\min(1/4,1-n_i\cdot n_j)\)。外侧间隔超过 1 时，其余间隔的有限阶导数至多多出这两个外变量的固定次正幂。大实 b 下 \((1+V)(1+U)\) 的负幂可以吸收它们。其余能量或角逆幂由充分大的维数吸收。平衡区的同一判断可在静系作，因三体不变量为 \(2\bar\xi_i\bar\xi_j(1-\bar n_i\cdot\bar n_j)\)，静系三体的单纯形权为这些不变量的 \(h-3/2\) 次幂。故在此处斜率 3 的四重极只能来自四个 \(d_i\) 同时为零，三重极只需再考虑恰好三条为零。局部结论再沿 b 作亚纯延拓。这个论证没有排除更大斜率下的额外软区。

## 2　四重极与横向卷积

把其余角变量换为 \(t_i=\xi_i n_i/|K|\)，于是 \(\sum t_i=e\) 为单位向量。引入间隔
\[
 D_0=v_1,\quad D_1=v_2/v_1,\quad D_2=v_3/v_2,\quad
 D_3=\kappa^2 K^2/v_3 .
\]
每个 \(D_j=\ell_j d_j\)，其中
\(\ell=(\xi_1,\xi_2/\xi_1,\xi_3/\xi_2,K^2/\xi_3)\)，\(\prod\ell_j=K^2\)。仍用 \(P_i,Q_j\) 表示 D 的前缀、后缀。令 \(X_i=t_i^2\)。新边为
\[
 s_{0j}=Q_jX_j,\qquad s_{i4}=P_i,\qquad
 s_{ij}=P_i Q_j\left|t_j-\Big(\prod_{l=i}^{j-1}D_l\Big)t_i\right|^2.
\]
定义 \( [D^{-k}] \) 为同时提取四个 D 的 \(-k\) 次项。它只涉及有理多项式和 \(X_i\) 的反幂。式 (1) 的四重极系数等于
\[
 \frac{e^{-3\gamma b}}{2h\Gamma(h)}
 \sum_{\rm ord}\int\frac{d^{2h}t_1d^{2h}t_2}{\pi^{2h}}
 [D^{-k}]\big\{[(1+V)(1+U)]^{-k-1-2b}\mathcal R\big\},
 \qquad t_3=e-t_1-t_2.                                       \tag{2}
\]
可先对总横动量平方插入任意径向紧支撑测试函数，比较 \(\kappa\) 积分和总横动量积分，得到换元常数 \(4/\Gamma(h)^3\to1/\Gamma(h)\)。若单独单项不收敛，给各 \(X_i\) 加一般幂。取每条向量径向的有效指数严格为正且三个指数之和小于 \(2h\)，即得到绝对收敛域。再对这三个幂续回原值。分母全部被约去的一条腿只产生零动量处的接触分布，在 \(e^2=1\) 处给零。

[四重极程序](../src/v20backrad.py)先用 \(\lambda=y/z\) 的 \(z^3E\) 版本，因此大括号中的 \((1+V)(1+U)\) 换成 \(\Sigma\)。这一差别仅在次幂引入 \(-(3+2b)\) 倍首幂，因 \((1+V)(1+U)=\Sigma+\prod D\)。换回 E 时等价于给 \(\lambda\) 的裸次幂加 \((2+3b)\) 倍首幂。

以 \(g_{ij}=2t_i\cdot t_j\) 记内积。六种排序中总共只有 1072 个分子指数满足四轴最低赋值，压到 [109 个次幂项及两个首幂项](../results/v20backrad_q.json)。不含接触分布的项只需三个矩。记
\[
 G(a,c)=\frac{\Gamma(h-a)\Gamma(h-c)\Gamma(a+c-h)}
               {\Gamma(a)\Gamma(c)\Gamma(2h-a-c)},\qquad
 J=\int\frac{1}{X_1X_2X_3}=\frac{\Gamma(b)^3\Gamma(1-2b)}{\Gamma(3b)}.
\]
积分沿用式 (2) 的卷积规范。每个 \(g_{ij}/(X_1X_2X_3)\) 的积分为 \(J/3\)，因为三项相加的分子是 \(1-\sum X_i\)。余下的 \(g_{12}g_{23}/(X_1 X_2^2 X_3)\) 为 \((1-2b)J/3\)。后一式先固定 \(p=t_1+t_3\)，在 \(1/(X_1X_3)\) 泡中
\[
 \langle t_1^\mu t_3^\nu\rangle
 =p^\mu p^\nu/4 + (p^2g^{\mu\nu}-p^\mu p^\nu)/[4(2h-1)].
\]
以 \(4t_{2\mu}t_{2\nu}\) 缩并，再用 \(2p\cdot t_2=1-p^2-X_2\) 和 G 公式即可。[卷积程序](../src/v20backrad_sum.py)实际化简这些移位。逆 Mellin 的 \(L^3\) 乘子是 \(-1/6\)。表中有理因子尚须乘
\[
 b^{-2}e^{-3\gamma b}
       \Gamma(1+b)^2\Gamma(1-2b)/\Gamma(1+3b).
\]


## 3　三重极与一条自由间隔

以 \(\delta=0\) 处的 Laurent 系数计算。各间隔先在 0 减去一维 Taylor 多项式，记其中的 \(-k\) 次项为留数。三重极来自三条间隔的留数与第四条的有限部，另加四重留数对 \(\delta\) 的一次导数。先从 d 变量变到 D。此时每个一维有限部多出 \(-\log\ell_i\) 倍四重留数，四项相加刚好和 \(|K|^{2\delta}\) 的导数抵消。余下的导数只作用在 \([(1+V)(1+U)]^{-\delta}\)。

令 u 为自由间隔，左右外侧分别取 \(r=D_0,D_3X_3\)。内侧取 \(r=D_u\)，把相邻两腿交换的排序合并。交换将 \(D_u\) 取逆，两个相邻间隔各乘旧 \(D_u\)，其余不变。对另三条取留数后两段的被积函数相同，积分界在 \(r=\xi_{u+1}/\xi_u\) 处接合。两内段的有限部可用同一 \(r^\eta\) 定义，反向段换 \(\eta\to-\eta\) 不改变常数项。四种情形都只需在 \((0,\infty)\) 积分，取一般 b 下的 \(\eta^0\)。右外侧应同时保留 \(X_3^{-\eta}\)，它在径向简单极上引入一次横向导数。

对内侧相邻的两腿 i,j 令 \(p=t_i+t_j\)，取 \(p^2=1\) 求内圈，之后按齐次度恢复。定义
\[
 X=t_i^2,\quad Y=t_j^2,\quad P=1+r,\quad A=rX+Y,\qquad
 C=|t_j-rt_i|^2=PA-r .
\]
当一条间隔自由时，只会出现 X、Y、A、C、P、r 及第三腿平方的整数幂。积分后至多有一个与第三腿的混合内积需要处理，利用 \(\langle 2t_i\cdot t_k\rangle=(1+X-Y)p\cdot t_k\) 以及恢复尺度后的 \(2p\cdot t_k=1-p^2-t_k^2\) 即可。外侧自由时固定前两腿为内圈，不含 A、C 的反幂。外圈始终是式 (2) 下方的 G 函数。

[有理规约](../src/v20backrad_ib.py)先用 \(C=PA-r\)，再用 \(Y=A-rX\) 以及 \(r\mapsto1/r,\ X\leftrightarrow Y\) 取部分分式。XY 泡直接给 G，\(X^x C^c\) 泡为 \(G(-x,-c)P^{-2h-2x}\)。其余只需 \(X^x A^{-n}\)。当 \(x\ge0\)，平移至 \(t_i=p/P+v\)，所得积分为
\[
 \sum_{j=0}^x {x\choose j}(h+x-j)_j
 \frac{\Gamma(n-h-j)}{\Gamma(n)}r^{h+j-n}P^{n-2h-2x}.
\]
当 \(x=-m<0\)，引入一个 Feynman 参数并积分后得到
\[
 \frac{\Gamma(m+n-h)}{\Gamma(m)\Gamma(n)}
 \sum_{j=0}^{m-1}(-1)^j{m-1\choose j}P^j
 B_{1/P}(h-m+j,1+h-m-n).
\]
可取 X、A 的 Schwinger 参数为 \(\alpha,\beta\)，完成平方后的系数为 \(\alpha+P\beta\)，指数常数为 \(\beta(\alpha+r\beta)/(\alpha+P\beta)\)。令 \(t=\beta/(\alpha+P\beta)\) 并展开 \((1-Pt)^{m-1}\)，即得上式。

对 \(r^lP^p\) 的径向积分通常直接用 \(B(l+\eta,-p-l-\eta)\)。剩余一项是
\[
 I=\operatorname{FP}_{\eta}\int_0^1
 t^{u-\eta-1}(1-t)^{v+\eta-1} B_t(d+b,e+b)\,dt,\quad
 u=-l-p-j,\quad v=l,\quad d=1-m+j,\quad e=2-m-n.
\]
其中 \(d,e\le0\)。只需 I 的 \(b^{-2},b^{-1}\)。在内区减去 \(C_0/b\)，\(C_0=\binom{-d-e}{-d}\)，减项积分为 \(C_0\operatorname{FP}_\eta B(u-\eta,v+\eta)/b\)。对余式分别用
\[
 B_t(d+b,e+b)=\sum_{a\ge0}\frac{(1-e-b)_a\, t^{d+a+b}}{a!(d+a+b)},
 \qquad B_t(d+b,e+b)=B(d+b,e+b)-B_{1-t}(e+b,d+b).
\]
解析延拓后整幂不为零的 dlog 项不会给负幂，因为在 b=0 它们的简单极与减项逐幂相消。余下的移位共振项在 0 端要取 \(a+j'=-u-d\)，在 1 端取 \(a+j'=-v-e\)，其中 \(j'\) 是另一端因子的 Taylor 次数。未移位的共振项还贡献
\[
 \frac{C_0}{b}\partial_\eta
 \left.\left[
   \frac{(1-v-\eta)_{-u}}{(-u)!}+
   \frac{(1-u+\eta)_{-v}}{(-v)!}\right]\right|_{\eta=0},
\]
负的 Taylor 次数按零处理。这里用了 \(B(d+b,e+b)=2C_0/b+O(1)\)。[实现](../src/v20backrad_two.py)的 intB 按此截取两层。

逆 Mellin 的 \(L^2\) 乘子为 \(+1/2\)。另一个[导数程序](../src/v20backrad_deriv.py)只取迹的 \(b^0\) 项，以共同指数中 \(-2b\) 的一次导数除以 2 实现 \(\delta\) 导数。它先对 \(\Sigma\) 作导数再减去首幂，所给次幂的 \(b^{-2}\) 修正在前三色为 \((-8,6,1/2)\)。最后消去式 (1) 的 \(z^{5h}\)，即给次幂加 \(5h\) 倍首幂。

## 4　交叉检查

[交换测量腿的复核](../tests/v20backrad_check.py)对三重极的四个自由间隔分别求和后和正向结果逐色一致。另将同样规则用于两条旁观腿的四体树，去掉圈 UV 反项的色矩阵和 \(1/b\)，此时测量权为 \(z^{5+4b}\)，有三条间隔。[四体树程序](../src/v20backrad_uv.py)以全 3752 条原始记录计算两层，另读 [Mellin 的高阶结果](../results/v20backuv.json.gz) 与 [斜率 4 的独立面](../results/v20backfan_uvfour.json) 抽取斜率 2 的两层。首幂和次幂的三色、两个对数次数、两个 Laurent 层共 24 个有理数全部一致，见[比对表](../results/v20backrad_uv.json)。

## 5　完整 Laurent 有限项

前面的端点减法只需首两层。要取到有限项，可以把实际出现的不完全 Beta 积分 I 直接消去。设 \(a=d+b,c=e+b,B=\mathrm B(a,c)\)。把整数幂 \(t^{u-1}(1-t)^{v-1}\) 部分分式分解为 \(t^{k-1}\) 和 \((1-t)^{k-1}\)。带 \(((1-t)/t)^\eta\) 调节的两类积分在 \(\eta^0\) 上等于
\[
 \begin{aligned}
 I_0(k)&=\frac{B-\mathrm B(a+k,c)}{k},&
 I_1(k)&=\frac{\mathrm B(a,c+k)-{\bf1}_{k<0} B}{k}\qquad(k\ne0),\\
 I_0(0)&=-\partial_a B,&I_1(0)&=\partial_c B.
 \end{aligned}
\]
证明可先在 a、c 充分大的半平面将 \(B_t=B+(B_t-B)\) 在 1 端减去常数，再作分部积分。对 \(k\ne0\) 分别取原函数 \(R=t^k/k,-(1-t)^k/k\)。调节因子求导留下
\(\eta\int R((1-t)/t)^\eta B_t\,dt/[t(1-t)]\)。在 0 端 \(B_t\) 只含非整幂。在 1 端常数为 B，故有限项恰为 \(B\,\operatorname{CT}_{t=1}(R/t)\)。这就是上式的两项接触修正。对 \(k=0\)，在收敛的差项中直接换序即可。对 I 的亚纯延拓给出全部 b 的公式。

[高阶计算](../src/v20backrad_high.py)把上述公式连同外泡的 Gamma 比、一次导数及四重极的测量导数一起展开。原始迹的 b 幂参与卷积，测量导数只作用在共同指数。式 (2) 中的 \(1/(h\Gamma(h))\) 也保留到所需阶。所有 Gamma 函数的 Euler 常数与外部的指数因子相消。至相对四阶只会出现 \(1,\zeta(2),\zeta(2)^2,\zeta(3)\)。用 \(\zeta(4)=2\zeta(2)^2/5\) 后在 \((\zeta(2),\zeta(3))=(0,0),(1,0),(-1,0),(0,1)\) 四个有理点精确插值，各点均用正反两套测量腿数据核对。这里的点只是形式变量的取值。

[完整结果表](../results/v20backrad_high_rr.json)的 lp、nlp 各按 \(b^{-3},b^{-2},b^{-1},b^0\) 排列，对应斜率 3 的 \(L^2\) 列。首两层和第三节的端点算法一致。用已留存的张量表复算的命令为 `python -B src/v20backrad_high.py rr`。四重极的完整 b 形式仍见第二节。

