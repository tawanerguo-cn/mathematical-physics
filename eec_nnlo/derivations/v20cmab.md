# FFf 的无切截 C 参数矩

取 Born 归一化、\(a=\alpha_s(Q)/(2\pi)\)、\(z=(1-\cos\chi)/2\)，提出 \(a^3 C_F^2T_Fn_f\)。计算
\[
 \mathcal C=6\int_0^1 z(1-z)C_{FFf}(z)\,dz.
\]
[直接求和结果](../results/v20cmab_total.json) 为 \(\mathcal C \simeq \mathbf{154.3523}\)。逐图累加最后两次不同网格、映射的绝对差，再加同味交换的换图差，得到 \(4.65\times 10^{-5}\)。交换项再考虑前一阶的变化时得到 \(6.74\times10^{-5}\)。这些数衡量离散化的敏感性，尚无严格的总误差界。保留更多数字仅供复算。

| 分量 | 对 \(\mathcal C\) 的贡献 |
|---|---:|
| \(V-2X+3B_f/2+D_3-10(F_0+H_0)/9+\Delta_M\) | −1.7212107232 |
| 四体干涉 \(H\) 的有限项 | 34.8092901519 |
| 实发射含两种转移及共同虚度补偿 | 121.2642125348 |
| 合计 | 154.3522919636 |

每对测量的权是 \(3s_{ij}[1-s_{ij}/(x_ix_j)]\)，其中 \(x_i=2E_i\)。自关联与背对背的端点 delta 权为零。使用 [FFf 全角匹配](v20ab_angles.md)。这里先对未测方向和测量角作积分，过程中不使用九个角点的数值。

## 三体和两体次级辐射的已知矩

把 [谱匹配](primary_match.md) 和 [共同虚度](v20ab_finite.md) 作用于 C，得到
\[
 \mathcal C=V-2X+\tfrac32 B_f+D_3-\tfrac{10}{9}(F_0+H_0)+\Delta_M
   +[\nu^0]\, (H+\mathcal S+\mathcal K+R_{\rm PP}+R_{\rm PG}+R_{\rm PS}+R_{\rm SS})
   -4\operatorname{Res}_{\nu=0} L .
\]
所有符号均已带 C 权。V 取 [次级线的精确式](../results/ab_secondary_moments.json)，\(D_3,F_0,H_0\) 取 [局域核的精确矩](../results/loc3_mom.json)，\(B_f\) 用同一程序对 [NLO 的 BNf 行](../src/nlo.py) 积分。X 是同味交换中单泡的去色系数，它在本色中乘 \(-2\)。H 是四体干涉，\(\mathcal S,\mathcal K\) 是初级实发射的软和共线转移，\(R_{\rm PG}\) 已计入两个等价排序。L 表示统一 Mellin 质量时需要的补偿。四、五体的 C 权在消去 \(\nu\) 前一次性施加。

在无质量三体上用 \(Y+Z+S_3=1\)。树振幅 \(Y/Z+Z/Y+2S_3/(YZ)\) 乘 C 权后，对固定 \(S_3\) 积掉 Y，得到
\[
 -12 S_3-12 S_3\frac{1+S_3}{1-S_3}\ln S_3 .
\]
因此树矩 \(A_j=\mathcal L[T\ln^j S_3]\) 为
\[
 A_j=-\frac{12(-1)^j j!}{2^{j+1}}+
  12(-1)^j(j+1)!\big[2\zeta(j+2)-2-2^{-j-2}\big].
\]
用 \(A_0,A_1,A_2\) 对照原有 GPL 矩。另一个所需的 \(A_3\) 同时得到。质量移位和 NLO 矩为
\[
\begin{aligned}
 \Delta_M &=\tfrac23[-A_3/3+3A_2/2-(5-\pi^2/3)A_1
 -(6\zeta_3+\pi^2/2-19/2) A_0],\\
 B_f&=18759/140-7\pi^2-2728\zeta_3/35 .
\end{aligned}
\]

## 次级对的解析角平均

设 \(u=s_{34}\)，\(a=s_{134},b=s_{234},S=1+u-a-b\)。本节 a 表示不变量。取
\[
 \begin{gathered}
 t,g,r\in(0,1),\quad d=1-g,\quad s=1-t,\quad
 a=t(g+dr),\quad b=t[1-dr],\quad u=t^2g,\\
 S=s(1-tg),\quad A=a-u,\quad B=b-u,\quad
 X=1-b,\quad Y=1-a,\quad G=ab-u=t^2d^2r(1-r).
 \end{gathered}
\]
相空间 \(da\,db\,du/u=t d^2\,dt\,dg\,dr/g\)。次级母粒子能量与动量为 \(E=t(1+g)/2,\ k=td/2\)。在其次级对静系取衰变单位向量 n，令 \(w=n_z\) 指向母粒子飞行方向，x 轴在初级腿与母粒子的平面内。定义
\[
 D_1=s_{13}-s_{14}=d_1 w+\xi n_x,\qquad
 D_2=s_{23}-s_{24}=d_2 w-\xi n_x,
 \quad d_1=\frac{A(a+b)-2uX}{td},\quad d_2=td-d_1,\quad
 \xi^2=\frac{4uSG}{t^2d^2}.
\]
倾角固定时 \(x_3=E+kw,\ x_4=E-kw\)。对任意二次衰变密度
\[
 T(n)=T_x n_x^2+T_y n_y^2+T_z w^2 +\frac{\xi}{4utd}T_c n_x w
\]
只需要 \(\overline T=(T_x+T_y+T_z)/3,T_z,T_x,T_c\)。在 [有理张量程序](../src/v20cmab_form.py) 中直接收缩这四个组合。令
\[
 \rho=k/E,\quad J_0=-\ln g/(2\rho),\quad
 J_{j+1}=\frac{J_j-1/(2j+1)}{\rho^2}.
\]
这里 \(J_j=\langle w^{2j}/(1-\rho^2w^2)\rangle\)。\(\rho\) 小时使用 \(\sum_{m\ge0}\rho^{2m}/(2m+2j+1)\)。

PP 两腿给 \(3SG\overline T/(XY)\)。SS 两腿给
\[
 3u\left[\overline T-\frac{u}{E^2}
 \left(J_1 T_z+\frac{J_0-J_1}{2}(3\overline T-T_z)\right)\right].
\]
混合对取一条初级腿及两条次级腿之和。记 \(\delta=d_1-Ak/E\)，
\[
\begin{split}
 Z_T={}&\delta^2\left[J_2 T_z+\tfrac12(J_1-J_2)(3\overline T-T_z)\right]\\
 &+\xi^2\left[\tfrac12(J_1-J_2)T_z+
  \tfrac18(J_0-2J_1+J_2)(2T_x+3\overline T-T_z)\right]\\
 &+\frac{\delta\,SG}{(td)^3}(J_1-J_2)T_c .
\end{split}
\]
则混合权为
\[
 3 A[1-A/(2XE)]\overline T-\frac{3}{2XE}Z_T .
\]
证明时将两腿的 \(s_{1j}^2/x_j\) 相加，先提取 \(A^2/(2E)\)，余项等于
\((\delta w+\xi n_x)^2/[2E(1-\rho^2w^2)]\)。方位角只需二次和四次矩 \(1/2,3/8\)。测量另一条初级腿的积分相同，故混合权最后乘 2。

四体 H 使用 [四个精确自旋行](../data/v20ab_hspin.json)，把 \(T=u\mathcal H/16\) 同时投到上述三类测量。在五体混合和次级对上，T 分别取 [球面原函数](v20ab.md) 的 \(T_{\rm PS}/8,\ T_{\rm SS}/8\)，保留额外的初级衰变分数 \(\lambda\)。\(T_{\rm PS}\) 已按能量权包含初级胶子。PS 和 SS 均使用 r 的两个半区。令 \(h=1-\lambda,\ a_\lambda=(-2h+h^2/2)/\lambda\)，可把混合核拆为
\[
 T_{\rm PS}=h\,T_{\rm SS}-(\lambda a_\lambda+1/2)B_*+
  S\lambda^2 H_g/4.
\]
这里 \(T_{\rm SS}=h S H_q/2-a_\lambda B_*\)。[五体程序](../src/v20cmab_real.py) 将上式前两项和 SS 计入 q，末项计入 gluon。


## 初级两腿及质量补偿

初级测量的虚度写作 \(m=t^2 g\)，上节所有 \(u\) 暂改为 m。实际次级虚度为 \(u=h m,\ 0<h<1\)。记 \(\sigma=1-h,\ z=S/(XY),\ Z=Sm/(AB)\)。由
\(X=1-b,\ Y=1-a,\ m=1-X-Y+zXY\) 得
\[
 dX\,dY\,dz=\frac{da\,db\,dm}{XY}.
\]
因此 [初级公共质量公式](v20ab_closure.md) 给出的 PP 和 PG 两块合为
\[
 \int dt\,dg\,dr\,dh\, (hm)^\nu
 \frac{t^3d^2 S G}{8XY h}
 \left[\sigma\big(C_{\rm PP}+2 C_{\rm PG}\big)
     -\frac{8h}{\sigma m}G_{\rm Born}\ln Z\right].
\]
\(C_{\rm PP},C_{\rm PG}\) 是 [未测球面的单位角有限部](v20ab.md)，不含已转移的共线对数。\(\sigma\to0\) 时括号内的奇点相消。这一步在 [齐次有理分子](../src/v20ab_fastpp_build.py) 中完成，除掉共同的 \(\sigma\) 后才数值代入。

软和共线转移使用 [原来的 \(\mathcal S,\mathcal C\)](v20ab_allmass.md)，这里分别记作 \(\mathcal S,\mathcal K\)。二者都在三维变量 \(t,g,r\) 上进行，令
\[
 \mathcal B(\nu)=\int dt\,dg\,dr\, (t^2g)^\nu
  \frac{td^2}{g}\frac{3S G}{XY}\frac{G_{\rm Born}}{12},
 \qquad
 G_{\rm Born}=8\left[\frac G{a^2}+\frac G{b^2}
            +\frac{2S(1+u)}{ab}\right] .
\]
软项给该核乘
\[
 (\ln(Su Z))^2+2\operatorname{Li}_2(1-Z)-6+6\ln S-4\ln^2 S .
\]
共线项给该核乘前述原式的 \(\Xi\)，其中 \(b_{\rm split}=B/u,\ l=\ln(Su)\)。统一虚度的 \(L\) 则给该核乘 \(\zeta_3+\zeta_2\ln(S/G)\)。

\(\mathcal B,L\) 的单极可另用普通积分验证。在 \(u=0\) 固定 a、b，测度简化为 \(2S(X/Y+Y/X)\,da\,db\)。利用对称性并取 \(a=q,\ b=(1-q)v\)，得到
\[
 4\int_0^1dq\,dv\,(1-q)(1-v)(1-v+qv)
 \left(1,\ln\frac{1-v}{qv}\right)
 =\left(\frac79,\frac{113}{54}\right).
\]
故共同虚度的补偿是 \(-28\zeta_3/9-226\zeta_2/27\)。实发射结果的极点核对还要在 \(\nu^{-1}\) 加上 \(28\zeta_2/9\)。[程序](../src/v20cmab_spin.py) 对 L 内使用相反的符号，因此计算出的留数乘 4 即为补偿。

## 逐项积分和端点检验

在所有变量上取正比值 \(v/(1-v)\)，按该比值是否大于 1 分区。高端区再取倒数。对正的分母多项式，以竞争的最低单项式细分锥，对每个锥用
\[
   y_i=\prod_j\eta_j^{m_{ji}},\qquad
   \eta_j=\left(\frac{x_j}{c_j+(1-c_j)x_j}\right)^{p_j}.
\]
这里 \(y_i\) 是取过倒数后的比值，\(0<x_j<1\)。雅可比包含 \(|\det m|\)。[分区程序](../src/v20cmab_geometry.py) 对每个初始立方都在有理数上验证
\(\sum_m|\det m|/\prod_j\sum_i m_{ji}=1\)。H 和两种转移共用 22 张三维图。PP 和 PG 共用 122 张四维图，q 为 84 张，gluon 为 112 张。所有分子先在有理数域合并，[变换程序](../src/v20cmab_codegen.py) 再把它们写成比值变量的多项式，便于在矩形网格上分方向求和。

[整数赋值](../src/v20cmab_orders.py) 按 \(g,r,t,h\) 或 \(g,r,t,\lambda\) 的带符号端点阶排列，负号表示趋一。PP 与 PG 的质量单极只可能出现在 \((1,0,0,0),(0,0,0,1),(1,0,0,1)\)。混合测量只有 \((1,0,0,0)\)，SS 无质量单极。另有两种表观的单极。PG 的 \((0,-1,-1,0)\) 对应被测能量 Y 变小，两条角对数趋于相等，前面的留数相反。q 和 gluon 的 \((0,0,0,1)\) 是初级衰变参数趋零。相消分别沿用 [初级有理恒等式](../src/v20ab_ppglobal.py) 和 [张量逐列检验](../tests/v20ab_allres_check.py)。它们在测量角积分之前成立。在这些轴上也可将插值乘以一次变量，常数项按有限部积分，只在相消后的总和中使用。

每个质量因子写成 \(U(x)\prod_i x_i^{\gamma_i}\)。只要在端点提出必要的 \(x_i^{-h_i}\)，再把显式对数写成各轴的 \(\ln x_i\) 与正解析单位的对数之和，每一轴的幂矩就是
\[
 \int_0^1 x^{m-h+\gamma\nu}\ln^j x\,dx
 =\frac{(-1)^j j!}{(m+1-h+\gamma\nu)^{j+1}} .
\]
对原点有解析单位乘上的对数，自旋中的 \(J_i\) 和干涉中的二对数分别按 \(\ln g\) 和反射恒等式分离。球面积分的
\(\operatorname{atanh}\sqrt{1-\chi}/\sqrt{1-\chi}\)
在 \(\chi=1\) 处用 Taylor 级数。为了避免把该点的人造奇点带入拆出的 \(\ln\chi\) 系数，先把系数改写成 \((1-\chi)^2\) 乘原点有限阶 Taylor 多项式，使差值为 \(O(\chi^{m+1}\ln\chi)\)，差值仍在无显式对数的函数内计算。这个操作只改变插值误差。未对这类有限阶提取声称几何余项界。

[积分程序](../src/v20cmab_moment.py) 在 \(x_j=\sin^2[(2j+1)\pi/(4n)]\) 上将乘子改成 Lagrange 插值多项式，按上式逐轴积掉。对每个基函数保留足够阶数的 \(\nu\) 展开，最后乘回 \(U^\nu\) 的系数。用加倍阶数的相邻有限和之差可写成无切截的逐项解析级数。三维和四维程序的离散误差用不同阶数及变换的差值衡量。

这里可以证明固定提取阶的级数也收敛。先对[全部图](../results/v20cmab_charts.json)检查正分母，要求每个分母有一个单项式同时达到本图所有方向的最低次。提出这项后余下解析因子在闭立方上严格同号。三角的分母 \(td\) 在单独 \(d\to0\) 的射线上可少计一个 d，因两项二对数之差与 \(\ln[s/(1-tg)]\) 均含 d。两者在 \(s,d\) 同时趋零的图上先作二对数反射并提出各自的显式对数。共线转移中，令 \(v=B/b\)，则
\[
 -3\ln(1-v)/v^2-9/2-3u/B
 =\sum_{j\ge1}3v^j/(j+2)
\]
在 \(v=0\) 正规。H 与转移的整数赋值均不低于 \(-1\)，只在 \((1,0,0)\) 有质量单极，SS 在该方向也正规。

提出每轴至多一个单极后，余下非解析项均来自上述球面积分对数的有限阶拆分。以 \(\chi=x^\alpha U(x)\) 表示其自变量，在 \(\chi=0\) 附近该项为 \(\chi^{m+1}\ln\chi\) 乘解析单位或解析函数。取 \(m\ge5\)，改用 \(x_i=(1-\cos\theta_i)/2\)，则各轴至多四次的混合偏导连续，且可作偶周期延拓。逐轴对余弦系数分部积分四次，得到 \(O(\prod_i(1+n_i)^{-4})\)。同一轴上 \(T_n(1-2x)\) 的一阶导数至多为 \(2n^2\)。故级数在每轴至多求一次导数的混合范数中绝对收敛。节点插值将高频折回不高于其本身的阶数，所以上述范数中的插值误差只由常数倍的频率尾控制。每个单极的有限部只需一次减端点值，负次幂来自端点取值。这些都是该范数下的连续泛函。由此可交换逐图插值极限和每个所需的 Laurent 系数提取。此论证只说明收敛，没有估计导数常数。

在 [质量匹配](v20ab_finite.md) 下，H 的唯一极点应为 \(2H_0/(3\nu)\)。设实发射五块与两种转移相加后，在单极加上 \(28\zeta_2/9\)。其三极、双极、单极依次应为
\[
 \frac43 A_0,\qquad \frac23(2A_1-3A_0),\qquad
 \frac23[A_2-3A_1+(5-\pi^2/3)A_0+F_0].
\]
这些值只参与独立核对，未用来修正任何有限项。

## 同味交换项与两个坐标选择

与三体矩 \(A_j\) 无关，X 的对数只乘在 [同味四夸克交换](exch.md) 的核上。记前述 C 权下的 \(-C_4^0\) 和 \(-C_4^0\ln(s_{23}s_{34})\) 两矩为 \(B_{\rm X},L_{\rm X}\)，则
\[
 X=\tfrac23(L_{\rm X}-10B_{\rm X}/3).
\]
[方位角积分](../src/exch.cpp) 保留四个不同的腿排序，重数为 \(2,1,2,1\)。[第一条路径](../src/v20cmab_exchange.cpp) 使用上文 \(m=t^2g\) 的配对坐标，C 权与雅可比的乘积为 \(3SG t^3 d^2/(XY)\)。未测方向余下的极角变量 \(\lambda'\) 在 \(Z=Sm/(AB)\) 两侧分开为 \(Z v\) 与 \(Z+(1-Z)(1-v)\)。第二条路径直接在原来固定角的积分外再积 \(6z(1-z)\,dz\)。对每个积分变量的两半都作 \(x^5/2\) 或 \(1-x^5/2\) 代换，每半用 n 个 Gauss–Legendre 节点。

| n | 配对坐标 X | 固定角坐标 X | 两者差的绝对值 |
|---:|---:|---:|---:|
| 14 | 4.9860777395 | 4.9858711299 | \(2.07\,10^{-4}\) |
| 18 | 4.9859879356 | 4.9859567864 | \(3.11\,10^{-5}\) |
| 24 | 4.9859744355 | 4.9859713846 | \(3.05\,10^{-6}\) |

[记录](../results/v20cmab_exchange.json) 采用第一条路径的 24 阶值。两条路径共用方位角平均，数值 \(B_{\rm X}\) 与 [NLO 精确矩](../results/loc3_mom.json) 的差依次为 \(-6.10\,10^{-8},7.95\,10^{-8}\)。没有用该差校正 X。

若要把 X 写成逐项解析级数，可对分支后的四个开区间各自用 \([2^{-k-1},2^{-k}]\) 及其反射划分，取 \(k\ge1\)。每个紧盒上，从一阶 Gauss–Legendre 乘积和起，对所有方向同时倍增，相邻阶数之差的级数给出该盒贡献。盒内函数由正分母、实根和对数组成，在闭盒附近解析。先完成盒内级数，再求各盒之和。绝对可积性由[交换干涉的极限](exch.md)和 C 权给出。具体地，若未分辨的三腿为 \(2,3,4\)，记 \(V=s_{234}\)。内部各对满足 \(3s_{ij}(1-z_{ij})\le3V\)。对含腿 1 的测量，\(x_1=1-V,\ x_i-s_{1i}\le V\)，故 \(3s_{1i}(1-z_{1i})\le 3(x_1 x_i-s_{1i})\le3V\)。这一因子使三共线的 \(dV/V\) 连同单泡对数可积。单一共线在两侧振幅中只出现一次，尚未拆分角函数之前已可积。这里给出的分盒级数只用于说明解析表示，表中实算用上述两套完整区间的直接求和。

## 数值稳定性与核验

[总表](../results/v20cmab_total.json) 保留输入的符号表达式、各块有限项、实际负幂残差和旧抽样比较。实发射的三套全图等阶网格及按方向加密的结果如下。表内四体与交换统一使用各自的高阶结果，便于比较五体网格。前三行对质量指数非零的轴均用一次减端点值。后三行根据[整数赋值](../src/v20cmab_orders.py)仅对幂次为 \(-1\) 的轴作减法。

| 五体选择 | \(\mathcal C\) | 最大实发射极点残差 |
|---|---:|---:|
| 每轴 11 点 | 153.92653828 | \(1.29\,10^{-2}\) |
| 每轴 17 点，改变尺度与提取阶 | 154.34035376 | \(1.18\,10^{-3}\) |
| 每轴 22 点，再次改变尺度与提取阶 | 154.35533233 | \(6.32\,10^{-5}\) |
| 318 图按方向选择阶数 | 154.35228591 | \(2.63\,10^{-6}\) |
| 其中 90 图再加密 | 154.35229141 | \(9.25\,10^{-7}\) |
| 其中 21 图再加密 | 154.35229196 | \(1.05\,10^{-6}\) |

先在 16 阶网格上依次压去各轴的最后三个 Chebyshev 模式，据各个 Laurent 系数的最大变化给该方向分配阶数。第一轮追加选取与 22 点网格相比至少一项绝对变化大于 \(10^{-6}\) 的图。第二轮在这批图中选取第一轮前后变化大于 \(3\,10^{-7}\) 的图，每轴再加三个节点，改变映射尺度与对数提取阶。最后一轮总值变化为 \(5.52\,10^{-7}\)，实发射单极残差略有增大。

对每图、每通道取最后两个不同配置下有限项的绝对差，再累加这些差。未另加密的图取 22 点与首轮方向选择的结果。五体合计 \(4.00\,10^{-5}\)。四体及两种转移比较每轴 20 和 26 点，逐项累加 \(4.50\,10^{-7}\)。X 的换图差乘 2 后为 \(6.10\,10^{-6}\)，若取同一路径从 18 到 24 阶的变化则是 \(2.70\,10^{-5}\)。四体 H 全部负次幂的最大偏差为 \(6.67\,10^{-13}\)，共同虚度补偿的极点和有限项对照解析结果的差均在 \(2.1\,10^{-13}\) 内。

[直接角核对照](../tests/v20cmab_check.py) 另取五个相点。初级测量与原球面原函数比较，混合和次级测量用原张量和 112 个极角、8 个方位角节点直接积分。四体用 MCFM 振幅在四个不同方向重建二次型并作同一角积分。35 项中 \(|a-b|/(1+|a|)\) 的[最大值](../results/v20cmab_anglecheck.json) 为 \(2.29\,10^{-14}\) 以内。整色结果与[早期抽样](../results/audit3_summary.json)的 \(154.4850\pm0.2586\) 及[另一组抽样](../results/v6ff.csv)的 \(154.2805\pm0.3032\) 分别相差 0.51、0.24 个各自的标准误。它们与本计算共享部分振幅和匹配公式。两组抽样均未进入求和。

## 复算

在项目目录用 Python、NumPy、SciPy、SymPy、mpmath、python-flint、psutil 与支持 C++17 的 g++。中间的有理分子与数组在 build/v20cmab 下按需生成。以下命令默认读取已有逐图结果并续算缺项。若需全部从头复现，可在独立副本中省去 build/v20cmab 及 results/v20cmab 开头的文件，保留其余输入。

~~~powershell
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python src/v20cmab_codegen.py
python tests/v20cmab_check.py
python src/v20cmab_run.py HT 20 26
python src/v20cmab_run.py Pqg 11
python src/v20cmab_run.py Pqg 17 --scale 1.3 --dep 10 --suffix _scaled
python src/v20cmab_run.py P 22 --scale 1.08 --dep 6 --suffix _fine
python src/v20cmab_run.py qg 22 --scale 1.08 --dep -6 --suffix _fine
python src/v20cmab_refine.py Pqg rank
python src/v20cmab_refine.py Pqg first
python src/v20cmab_polish.py focus 1e-6
python src/v20cmab_polish.py focus2 3e-7
python src/v20cmab_exchange.py 14 18 24
python src/v20cmab_finish.py 1e-6 3e-7
python tests/v20cmab_complete.py
~~~

[完整性检查](../tests/v20cmab_complete.py) 复算 NLO 的解析矩，核对混合幂次和对数的 Laurent 投影、分批与整张量相等、所有图的正分母最低单项和端点幂次，并从原始分图表重组最终结果。运行检查只需已有的逐图数据和由第一条 Python 命令生成的中间表。
