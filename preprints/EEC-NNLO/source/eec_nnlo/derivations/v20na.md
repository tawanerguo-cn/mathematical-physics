# FAf 的次级对质量调节与开角组装

本文给出 \(C_F C_A T_F n_f\) 非单态系数的开角求值法。角变量 \(z=(1-\cos\chi)/2\)，取 \(0<z<1\)。用 Born 归一、单位 \(dz\)、\(a=\alpha_s(Q)/(2\pi)\)，固定 \(\mu=Q\)。以下所有相空间均采用 [CDR 约定](cdr_phase.md)，记 \(\beta=-\epsilon\)。不含角端点分布。

## 从已配对的三、四体到一条质量线

令 \(H_3\) 为[已匹配三体](v20hard.md)的 FAf 列，\(H_4\) 为[四体有限差](v20virt.md)中提出外层 \(C_F\) 后的 \(C_A T_Fn_f\) 列。[五体指数减法](v19soft.md)的 \(R_*=R-S-D+O\) 在此色没有 \(O\)，五体的真实末态只需带标号 \(a,\bar a,c,d,g=q,\bar q,Q,\bar Q,g\)。令 \(K=c+d,\ s=K^2\)。S 去掉 g，D 去掉 c、d。分别用本行保留的硬系统质量平方 \(H_I\) 构造

\[
 {\cal F}(\beta,\nu)=
 \int \left[R(s/H_5^{\rm mass})^\nu-S(s/H_4^{\rm mass})^\nu
              -D(s/H_3^{\rm mass})^\nu\right].
\]

此处 \(H_j^{\rm mass}\) 是质量平方，与对应的截面项 \(H_j\) 区分。记 \({\cal A}\) 为[同方案角投影](v20ang.md)的 FAf。原组装要求

\[
 C_{FAf}=H_3+H_4+[\beta^0]({\cal F}(\beta,0)-{\cal A}).
\]

因此下文得到的五体项可整体替代原双差、单对面和三共线面的组合。两法只能选一套。

软减法仍在 \(\nu=0\) 邻域成立。g 软时 R 与 S 的质量因子之比为 \(1+O(E_g)\)，c、d 同软时 R 与 D 同理，因子中的共同 \(s^\nu\) 保留。只有 c、d 合并和 c、d、g 三重合并可留下纯角对数。可按以下办法逐项核对。

* 在 [原始 CDR 迹](../src/cdrq5.py) 上，把四个维数幂分别通到公共分母
  \(s_{cd}^2 s_{acdg}^2 s_{\bar a cdg}^2 s_{cdg}^2
    s_{acd}s_{\bar a cd}s_{ag}s_{\bar a g}s_{cg}s_{dg}\)。
  内边取 \(O(\lambda^2)\)，外边在并合时按能量成比例，保留一般一次法向偏移。两对互不相交时，两对间交叉子矩阵的一次偏移是行、列两种变化之和，保留独立二次修正。分母给 \(\lambda^k\)，r 个独立共线法向给体积 \(\lambda^{2r}\)。除次级对及三共线主面外，分子低于 \(k-2r+1\) 次的系数全为零。次级对保留到 \(k-2r\)，三共线另见[逐标号计算](v20natri.md)。
* 对 g 软与次级对并合的混合面，按 [v19](v19soft.md) 第 1 节保留独立的 \(w=s_{cdg}/\lambda^2\)。分母阶数 16，四个维数幂的分子在第 10 阶之前全零，第 10 阶均含 \(w^2\)，所以没有额外混合极点。[整除测试](../tests/v20na_power.py)和[记录](../results/v20na_power.json)始终使用未对外腿做平均的原迹。

* S 中 g 和某硬腿并合时，同一端的各条偶极子指数趋同，FAf 的该端色荷和为零。D 中 c、d 向硬夸克并合时，相关双软核的首项与远端无关，仍由端点色荷和消去。向硬胶子并合时色荷和不为零，计入三共线。其余各面的能量界及硬系统退化处的平坦指数与 [v19](v19soft.md) 相同。

在这些面做径向减法。次级对和三共线各带 \(\lambda^{\beta+\nu}\)、\(\lambda^{2\beta+\nu}\)，这里 \(\lambda\) 改记相应的平方角尺度。剥去两个径向极点后，余下积分在原点邻域全纯。先对光滑测量成立，按[内区角流](v18physical.md)局部化到固定开角，或在下文直接消去探测器 delta。于是

\[
 {\cal F}(\beta,\nu)=\frac{P(\beta)}{\nu+\beta}
   +\frac{T(\beta)}{\nu+2\beta}+{\cal E}(\beta,\nu).
\]

两个单极的留数必须在各自的极线求值。写 \(P_j=[\beta^j]P,\ T_j=[\beta^j]T\)。嵌套角有 \(P_{-1}+T_{-1}=0\)。比较两条坐标轴得到

\[
\begin{aligned}
 [\beta^0]{\cal F}(\beta,0)&=[\nu^0]{\cal F}(0,\nu)+P_1+\tfrac12T_1,\\
 {\cal F}(0,\nu)&=P_{-1}\nu^{-2}+(P_0+T_0)\nu^{-1}+O(1).
\end{aligned}
\]

第二式可独立检验五体数值程序。它没有用来拟合有限项。

## 两个留数和双软项

令 \(\mathcal L_\beta\) 是剥去颜色的硬三体树积分，\(H,A,B\) 为 \(q\bar q,qg,\bar qg\) 三条归一化边。写

\[
 U=-H^\beta+W,\quad W=A^\beta+B^\beta,\qquad
 k=e^{-\gamma_E\beta}/\Gamma(1+\beta),
\]
\[
 p_{ij}=\beta\!\int_0^1\!x^{i\beta}(1-x)^{j\beta}
 \left(1-\frac{2x(1-x)}{1+\beta}\right)dx .
\]

\(p_{ij}\) 等于 \(\beta[\mathrm B(i\beta+1,j\beta+1)-2\mathrm B(i\beta+2,j\beta+2)/(1+\beta)]\)。在 \(\nu=-\beta\) 上，单对原权 \([x(1-x)]^{2\beta}\) 降成 \([x(1-x)]^\beta\)。R 中两条胶子皆可裂变。S 外端各分得一半母腿色荷，软积分后多出 \(x^\beta\) 或 \((1-x)^\beta\)，内偶极指数平坦。D 中先合并次级对，再积软母腿，给同一分数矩乘 \(U\)。两个软插入各带 \(k^2g_1^2=1\)。因而

\[
 P=\frac{2kp_{11}}\beta\,G_A
 -\frac{\mathcal L_\beta[(2U-W)p_{11}+Wp_{21}]}{\beta^3},\qquad
 T=\mathcal L_\beta[1]\left(
 \frac1\beta+\frac{4\pi^2-21}9+
 \beta\,\frac{192-312\zeta_3-49\pi^2}{54}
 +O(\beta^2)\right).
\]

第二式的角与分数积分见[三共线解析解](v20natri.md)。

为避免求四体树的一次维数导数，在上式取
\(G_{A*}=k\mathcal L_\beta[U+g_{11}-2]/\beta^2\)，其中 \(g_{11}\) 按[分支矩](v20ang.md)定义。以星号表示在 \(P,{\cal A}\) 中均作此代换。由于
\(p_{11}/\beta=2/3-10\beta/9+\cdots\)，
\(p_{22}/\beta=2/3-23\beta/9+\cdots\)，有
\[
 P_1-{\cal A}_0=P_{*,1}-{\cal A}_{*,0}
     +\frac{26}9[G_A-G_{A*}]_0.
\]
最后的四体差可由 [NLO](v17check.md) 给出。[求值器](../src/v20na_residue.py)用三体 Gauss 超几何矩及 Gamma 函数生成系数。[九角记录](../results/v20na_residue.json)中 pair 第三项另用四体一次导数的旧网格作参考，实际组装只用上述不含该导数的差。

D 项可直接作四维积分。[双软变量](v9soft.md)中 \(s=H_d\alpha\beta' d_*\)，其中 \(\beta'\) 表示另一 Sudakov 分量。在四维 \(d_*\) 在 \([0,1]\) 上均匀，次级二体角平均给 \(\langle(x-y)^2\rangle=d_*/3\)，故相关核的平均为 \(2/(3d_*)\)。两个 Sudakov 分量的指数积分各给 \(e^{\gamma_E\nu}\Gamma(\nu)\)。于是
\[
 D(0,\nu)=\frac{2e^{2\gamma_E\nu}\Gamma(1+\nu)^2}{3\nu^3}
 \,\mathcal L_0[-H^\nu+A^\nu+B^\nu].
\]

## 四维真实项的角积分

对每个带标号的五体事件，R 依次分为 PP、PG、PS、GS、SS，代表 \(a\bar a,ag,ac,gc,cd\)，重数分别为 \(1,2,4,2,1\)。对 PP、SS 的 R 和 S 同乘 \((2K\cdot g/H_I)^\delta\)。PS 一起改用 \((s_{\bar a g}/H_I)^\delta\)，其中 a 是被测初级腿。此乘子在软面上相同，减差后可置零。PG、GS 已测 g，无需 \(\delta\)。先取 \(\delta^0\)，然后取 \(\nu^0\)。相关结果有 [S 的 PP 和 SS](v20nasoft.md)、[S 的 PS](v20nasoft_v.md)、[R 的 PG](v20napg.md)、[R 的 GS 和 SS](v20nags.md)。

五体原始有理核由 [cdrq5](../src/cdrq5.py) 的第二列得到，包括 \(1/128\)。令 \(N=c-d\)，四个常规向量为 \(a,\bar a,g,K\)。关于 \(N\) 的变量是 \(C=2a\cdot N,F=2\bar a\cdot N,G=2g\cdot N\)。令 \(t_g=2g\cdot K\)。[精确合并](../src/v20na_direct.py)给出
\[
 \sum_j\frac{1}{D_j}
 \left(P_j(C,F,G)+\frac{Q_j(C,F,G)}{t_g^2-G^2}\right).
\]
42 个 \(D_j\) 均与 N 无关。\(P_j\) 至多二次，\(Q_j\) 至多四次且关于 G 至多一次。把原迹中的两个次级胶子传播子通分，再用 \(G^2=t_g^2-(t_g^2-G^2)\) 作带余除法即得。[原始整数表](../data/v20na_direct.json.gz)也供其余测量调用。

### PP

固定四个常规向量后，先在 K 静系取 \(X=G/t_g\)。它在 \([-1,1]\) 上均匀。设 \(A_i=2i\cdot K,\ U_i=2i\cdot g,\ L_i=A_i-2sU_i/t_g\)。给定 X，
\[
 2i\cdot N=L_iX+\sqrt{1-X^2}\,\xi_i,\qquad
 \langle\xi_i\xi_j\rangle=(A_i A_j-2s\,s_{ij}-L_iL_j)/2 .
\]
Q 中 C、F 合次最多为三，所以只需该二阶方位矩。所得偶多项式为 \(b_0+b_2X^2+b_4X^4\)。通分后 \(b_0+b_2+b_4=0\)，由[整数整除测试](../src/v20na_average.py)验证，除以 \(1-X^2\) 后的均值是 \(-b_2-4b_4/3\)。

接着按[初级反冲球面](v20ab.md)的 PP 坐标，取 \(W=zxy,\ A=x-W,\ B=y-W,\ m=1-x-y+W,\ r=1-s/m\)。胶子两个角变量 \(u=2a\cdot g,\ v=2\bar a\cdot g\) 的范围是 \([0,rA],[0,rB]\)，两轴夹角半正矢 \(Z=mW/(AB)\)。分母中依赖球面的项恰为
\[
 u(A+s-u)\,v(B+s-v).
\]
按 u、v 逐个作带余除法。柱面 \(v=\mathrm{const.}\) 上 \(B^2 u=rBmW+(AB-2mW)v+2\sqrt{mW(AB-mW)(rB-v)v}\cos\phi\)，故余下仅单线矩和双线矩。

[PP 化简器](../src/v20na_pp.py)把容易抵消的单线原函数改写成
\(L_n(x)=\sum_{j=0}^\infty x^j/(n+j)\)，用 \(L_1=1+x/2+x^2/3+x^3L_4\) 及 \(L_1=1+xL_2\) 剥离几项有理式，和原常数项先精确合并。密度的相空间、测量和调节因子是
\[
   \frac{(xy)^2}2\,m r\, [m(1-r)]^\nu(mr)^\delta\,
          dx\,dy\,dr .
\]
按[阿贝尔角谱](v20ab_angles.md)的 12 张 PP 图和解析插值矩逐项求和。仅 \(r\to0\) 有 \(\delta\) 单极，在这些图上 r 的轴独立于质量奇异轴。写 \(r=r(x_3)\) 后使用
\[
 [\delta^0]\int_0^1x_3^{\delta-1}U^{\delta} f\,dx_3
   =\int_0^1\frac{f-f(0)}{x_3}\,dx_3+f(0)\ln U(0),
 \qquad U=mr/x_3 .
\]
其中 \(\ln m\) 部分在 \(r=0\) 可由 \(\partial_\nu\) 生成，故多取一次质量矩。[计算](../src/v20na_ppsum.py)同时检验四个 \(\delta^{-1}\) 系数。半角第 26 阶结果与 [S 的独立投影](../results/v20nasoft.json)在四列相差不到 \(2\cdot10^{-12}\)。

### PS

固定 a、K 和反冲 \(R=\bar a+g\)，写
\[
 X=2a\cdot R,\quad A=2a\cdot K,\quad B=2R\cdot K,\quad
 v=R^2,\quad F_R=2R\cdot N,\quad x=2a\cdot g,\quad y=2K\cdot g .
\]
于是 \(2\bar a\cdot N=F_R-G\)。先对 G 除去 \(y^2-G^2\)，余式为 \(c_0+c_1 G\)。其商为一般多项式项，余式的两个简单极点由
\[
 \frac{c_0-yc_1}{2y(y+G)}
 +\frac{c_0+yc_1}{2y(y-G)}
\]
给出。做第二项只需对第一项交换 \(N\to-N\)。依次对 x、y 部分分式分解后，[37 个有理式](../src/v20na_ps.py)在反冲球面上最多各含三条不同的仿射线。全集是
\[
 x,\ y,\ y+s,\ B+s-y,\ A+s+y,\ A+s+x+y,\ y+G.
\]
其中 \(x,y+G\) 是光状。分子在三线、双线和单线项中各至多为零、二、三次。单线用圆周矩，双线先投影到两向量张成的平面，垂直分量的一次矩为零，二次矩由单位球条件给出。双线标量和光状有限项见[球面公式](v20ab.md)第 1 节。给每个光状分母用自己的单位角截断，整色的对数留数相消。

三线标量也可完全消掉。写 \(L_i=a_i+\boldsymbol l_i\cdot n\)，
\(M_{ij}=a_i a_j-\boldsymbol l_i\cdot\boldsymbol l_j\)，\(u=M^{-1}a\)。则
\[
 \left\langle\frac1{L_1 L_2 L_3}\right\rangle
   =\sum_{i=1}^3u_i\left\langle\prod_{j\ne i} L_j^{-1}\right\rangle .
\]
先取正质量。Feynman 参数 \(x_i\ge0,\sum_i x_i=1\) 把左边变为单纯形上 \(2a\cdot x/(x^TMx)^2\) 的积分。它是切向量 \((u-x\sum_i u_i)/(x^TMx)\) 的负散度，三条边给出的正是右边。若第 k 条线重复，用 \(-\partial_{a_k}\) 作用整个恒等式。特别要略去右边第 k 项的双线矩导数，因为其中已没有第 k 条线。\(M\) 退化时先保留正的角截断，取整式连续极限。

这一步同时积掉未测 \(\bar a,g\) 的两个方向。[矩程序](../src/v20na_psang.py)和[编译器](../src/v20na_psgen.py)把 Gram 行列式保留在各子式内，在相同 q、h、t、\(\lambda\) 下复用与次级方位无关的子表达式。生成代码约 9 千次标量操作，其中约四分之三可供同一角环内的所有点共用。[独立检验](../results/v20na_pscheck.json)在光状分母平移 0.03 后将 86 个矩同直接球面求积比较，最大缩放差 \(4.5\cdot10^{-14}\)。

在 \(z=1/4,1/2,3/4\) 再用任意精度公式把同一平移降到 \(10^{-25}\)。三个整核与无平移有限项的缩放差均小于 \(2\cdot10^{-21}\)，编译结果与后者的缩放差均小于 \(1.1\cdot10^{-13}\)。

剩余次级方位还可解析表示。固定测量后 C、\(F_R\) 是 \(\cos\phi\) 的仿射函数。每个有质量球面矩与 \(\phi\) 无关，含 \(y+G\) 的双线矩只含有理函数乘仿射对数。对有理函数部分作一元部分分式。设 \(p\notin[-1,1]\)，选 \(D=\sqrt{p^2-1}\) 使 \(|p-D|<1\)，\(a>|b|\)。则
\[
 \int_0^\pi\frac{\ln(a+b\cos\phi)}{p-\cos\phi}\frac{d\phi}{\pi}
  =\frac{\ln[(a+\sqrt{a^2-b^2})/2]+
 2\ln[1+(p-D)b/(a+\sqrt{a^2-b^2})]}{D}.
\]
这是对两个因子的 Fourier 级数取常数项。对 p 求导得到重复极点，展开无穷远得到多项式矩。分母有表观实根时，可对所有项同时用 \(\cos\phi+i\eta\)，相加后取 \(\eta\downarrow0\)，不可分别丢弃极点。数值程序保留了直接的方位求和，未使用此公式来处理近简并根。

## PS 的外积分与两个端点

沿用[四体次级圆周投影](v20nasoft.md)的 q、h、t。令 \(e=1-z\)，
\[
 \begin{gathered}
 U=\frac{q(1-q)}{ze},\quad w=\frac{qh}e,\quad b'=\frac{(1-q)h}z,\quad g_0=U h^2,\\
 W=w+z(1-w)(1-b')=z+(2q-1)h+zUh^2,\quad
 D_0=1-tW,\quad s=t^2g_0,\\
 S=(1-t)(1-tg_0),\quad x_0=S/D_0,\quad
 I=t x_0W,\quad J=t(1+g_0)-2s-I .
 \end{gathered}
\]
其中 \(0<q,t<1,\ 0<h<h_{\max}=\min(e/q,z/(1-q))\)。次级被测能量为 \(tY\)，
\[
 Y=U\{z(1+g_0)+(1-2z)W+
    2\sqrt{ze(1-W)(1-b')(z+ew)}\cos\phi\}.
\]
用 \(0<\lambda<1\) 做初级未测对质量映射。输入球面核的七个量为
\[
 \begin{aligned}
 X&=(1-\lambda)S,\quad v=\lambda S,\quad
 A=(1-\lambda)I,\quad B=J+\lambda I,\quad s=t^2 g_0,\\
 C&=(1-\lambda)(2zx_0tY-I),\\
 F_R&=2(1-zx_0+\lambda zx_0)tY-2s-B.
 \end{aligned}
\]

记完整球面均值为 \({\cal M}\)，其归一化与 cdrq5 一致。含四种等价标号的密度为
\[
 f=\frac{2t^2(1-g_0)S^2}{q(1-q)D_0^3}
       \,s v (1-\lambda)^2 Y^2 {\cal M}
\]
乘 \(s^\nu v^\delta\,dq\,d\ln h\,dt\,d\ln\lambda\,d\phi/\pi\)。其中 \((1-\lambda)^2\) 分别来自测量和三体体积。写 \(f_s=f|_{\lambda=0}\)，此项需要先做 g 的完整球面积分。其值等于 [S 的 \(\delta^{-1}\) 核](v20nasoft_v.md)。所以
\[
 [\delta^0]R_{\rm PS}=
 \int s^\nu\,dq\,d\ln h\,dt\,\frac{d\phi}\pi
 \left[f_s\ln S+\int_0^1(f-f_s)\,d\ln\lambda\right].
\]
[实现](../src/v20na_refine.py)把 \(f_s\ln S\) 独立投影，对内部差的两项用相同方位节点。借助 q 与 \(1-q\) 同时变换，\(h\to-h\) 保持 W、s、Y 不变。对称化后质量零面只有偶幂与对数。这个局部展开是在固定的其余内点上陈述的，近重合角和其它端点要单独控制。

### 不依赖局部插值的级数定义

可用一组有序级数规定 PS 的精确常数。对 \(0<\nu,\delta\) 记 \(Y(\nu,\delta)\) 为上面写出的 \(f\,s^\nu v^\delta\) 的求和值。取五个单位坐标 \(q,h/h_{\max},t,\lambda,\phi/\pi\)，乘回对数测度的 \(1/[(h/h_{\max})\lambda]\)。直接使用已解析的球面均值。以下极限均可按 \(S_0+\sum_{j\ge0}(S_{j+1}-S_j)\) 定义为逐项求值的级数。

1. 固定正调节量，令各坐标距端点至少 \(2^{-j-2}\)，把通用 Gram 分母、光状线重合处和对数真数零点也用同样尺度的连续线性窗排除。固定窗后用每轴 \(2^n\) 个等分中点求和，先取 n 的极限，再移除窗。窗内分片光滑、紧支撑，求和误差 \(O_j(2^{-n})\)。无窗的真实核绝对可积。软和两个对数角均由正幂调节，其余负幂按上面的带标号整除和测量抑制可积。先取角均值不会增加绝对积分。窗可选择单调扩张，故逐层去窗的绝对误差可和。恒等退化的子式先取连续延拓。
2. 取 \(a_j=2^{-j-3}\)，令 \(Y_0(\nu)\) 为 \(2Y(\nu,a_j)-Y(\nu,a_j/2)\) 的极限。固定正 \(\nu\) 时只有软单极，误差 \(O_\nu(2^{-j})\)。

3. \(Y_0(\nu)\) 在原点亚纯，可能的质量极点不超过四阶。可用 [正支撑扇形](v18physical.md) 的带角分区作保守计数。固定正的开角，至少有三条硬方向；其余两腿各至多贡献一个软和一个平方角径向对数。也可由上面的两条极线、S、D 及其它真实探测对的阶数得到。令
\[
 c_j=\prod_{0\le k\le4,\ k\ne j}\frac{2^k}{2^k-2^j}.
\]
则 \(\sum_{j=0}^4 c_jY_0(a_{m+j})\) 的极限是 \([\nu^0][\delta^0]R_{\rm PS}\)。这是从 \(2^j\) 向零的四次 Lagrange 插值，全部负幂消去，误差 \(O(2^{-m})\)。各层按给定顺序取极限，不宣称多层误差界可直接相乘。

上面这组级数给出无待定常数的定义，数值上采用更快的有限部法。把 h 划为 \([0,h_0]\) 和 \([h_0,h_{\max}]\)。对成对的 \(q,1-q\) 共同取 \(h_0\) 为两个上界中较小值乘预设比例。近零区用 \(x=(h/h_0)^2\)，在等比节点上以 \(1,\ln x,x,x\ln x\) 插值，精确乘 \(d\ln x/2\) 的 Mellin 矩
\[
 \frac{(-1)^j j!}{2(k+\nu)^{j+1}}
 \left(U t^2 h_0^2\right)^\nu .
\]

外区对 \(\ln h\) 作有限区间变换，剩余 q、t、\(\lambda\) 和次级方位用分区 Gauss 或等角求和。临近小质量和小角时，代码对部分节点触发四倍精度重算。这个实现有截断与消减误差，近零区保留两阶对数多项式的做法只用于数值评估，不能把上面有序级数的收敛性当成有限阶实现的误差界。

## 数值结果

[三角组装](../results/v20na_three.json)每一列均使用上面定义的同一方案。下列小数位是为方便复算保留的计算记录。整色的主要波动来自 PS 外积分与 \(H_4\)，建议按约数引用。

| \(z\) | \(H_3\) | \(H_4\) | \([\nu^0]{\cal F}(0,\nu)\) | \(P_1-{\cal A}_0\) | \(T_1/2\) | \(H_5\) | \(C_{FAf}\) 约数 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/4 | −38.4591 | −338.3303 | −297.7509 | 136.3040 | −15.9087 | −177.3556 | −554 |
| 1/2 | −43.7035 | −221.9138 | −177.9503 | 93.0208 | −16.8065 | −101.7360 | −367 |
| 3/4 | −95.7350 | −320.6090 | −242.3175 | 131.2810 | −29.6503 | −140.6868 | −557 |

| \(z\) | \(\max\lvert \delta^{-1}\text{ 余差}\rvert\) | \(\nu^{-3},\nu^{-2},\nu^{-1}\) 原和减预测 | 最近两次 PS 差 | \(H_4\) 分区变化和 |
|---:|---:|:---|---:|---:|
| 1/4 | \(2.7\,10^{-6}\) | \(−1.36\,10^{-5},−0.00674,+0.166\) | 1.934 | 0.838 |
| 1/2 | \(2.7\,10^{-6}\) | \(+4.81\,10^{-13},−0.00251,+0.0647\) | 0.033 | 0.607 |
| 3/4 | \(8.4\,10^{-6}\) | \(+1.60\,10^{-6},+0.00173,+0.00398\) | 2.618 | 1.004 |

以[半角](../results/v20na_half.json)为例，保持其它项固定，PS 的四档积分给出的整色依次是 −370.132、−367.943、−367.320、−367.353。最后一档换了 q、t、\(\lambda\) 映射及 h 的分区、节点、方位阶数。最后两档接近不能单独支持百分位精度。质量负幂的独立检验给另一种误差诊断。把调节改成 \((s e^{-\ell})^\nu\)，由已知负幂还原。令 \(\ell\) 从 0 变到 −8，半角有限项从 −367.353 变到 −366.916。三处表值都取 \(\ell=0\) 的原和。这里只报告截断变化与局部核对，没有给出严格置信区间或全角统一尾界。

[交叉检查](../results/v20na_check.json)把 12 张 PP 图各取一个内点，在这三个角独立用条件圆周积分核对，36 点最大缩放差 \(4.24\cdot10^{-15}\)。九个角由 \(P\) 和原方案的角投影反推的三共线前两项，与解析值最大绝对差 \(2.58\cdot10^{-14}\)。另把 \(H_4\) 的三个减法面改用[独立的高阶积分](../results/v20virt_pedge.json)，保留原来四重积分与五体项不变。三个角的总和依次改变 −0.024、+0.074、−0.319，仍在表中分区变化的范围内。

## 复算

Windows 上用 Python 3.12，需能导入项目的 src、build/lib 下的 python-flint 及 NumPy、SciPy、mpmath、SymPy。GCC 需带 libquadmath，重建四体项还需要 gfortran 和[四体生成器](v20virt.md)的源文件。限制数值库为单线程。首次生成 PS 动态库须在项目目录执行，编译器的工作数组由单线程复用。

~~~python
from v20na import half, evaluate
print(half()["total"])  # 从已存各分支逐项相加
print(evaluate(.5,level=1,verbose=True))  # 重新生成该阶各项
~~~

第二种调用使用统一的常规阶数，和表中逐分支选择的较高阶数不同。可用 \(0<z<1\) 的其它开角，极端角的收敛速度、表规模和有限精度尚未验证。下列命令分别重建本页的基础表、局部测试和三角记录，另需上述各配套分支的结果文件。

~~~text
python src/v20na_direct.py
python src/v20na_pp.py
python src/v20na_residue.py
python src/v20na_psgen.py
python src/v20na_psgen.py --quad
python tests/v20na_power.py
python tests/v20na_validate.py
python src/v20na_ppsum.py 26
python src/v20na_refine.py 10 12 14 alt
python src/v20na_angles.py 1/4:0 3/4:0 1/4:1 3/4:1 1/4:alt 3/4:alt
python src/v20na_sides.py
python tests/v20na_test.py
~~~
