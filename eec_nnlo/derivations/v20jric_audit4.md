# 从 Mellin 留数抽取 RV 四阶极点并核验三阶极点

目标是用 [Mellin 正向留数](v20mellin.md) 的原始分母与标量圈核，检验旧五线约化的 \(b^{-4}\)。以下采用 \(b=-\epsilon\)。所有数均为 Born 归一的裸切口，未加反项。

|颜色| \([b^{-4}]A_{3,\mathrm{RV}}\) | \([b^{-4}]K_{3q;3}\) |仅 \(013715\) 的 \([b^{-4}]A_{3,\mathrm{RV}}\)|旧五线小计|K 所需修正|
|---|---:|---:|---:|---:|---:|
|[FFF](../results/v20jric_audit4_FFF.json)|0|0| \(1/3\) | \(127/480\) | \(11/10\) |
|[FFA](../results/v20jric_audit4_FFA.json)|0|0| \(11/72\) | \(101/1440\) | \(119/90\) |
|[FAA](../results/v20jric_audit4_FAA.json)| \(-15/16\) | \(-15\) | \(-127/288\) | \(-2203/5760\) | \(-337/360\) |

K 与 A 相差因子 16。旧值用于定位错误，新值已是完整的四极系数。该差额只适用于表中列出的旧版本。其余拓扑分别归入 plain、rot、eik 和 box，四个小计在三个颜色上均与原来相同。\(013715\) 依次指圈掩码 \(0,1,3,7,15\)。

## 输入和量纲

先用普通三重共线坐标，完成硬参数的尺度积分，然后在角面上做锥剖分。保留[Mellin 正向极点](v20mellin.md)所对应的齐次项，圈分母保持其原来的掩码与幂次。用到[同一套标量圈迹](../src/v20rvjet_scalar.py)。整个四极提取没有用到五线的测量分部、移圈恒等式或 RG 目标值。


[映射程序](../src/v20jric_audit4_link.py) 读取原始 1016 个 RV 几何，沿用每个几何的粒子置换和圈反向标记。在外腿已经重排成 01 测量的坐标中，[全部相关射线](../results/v20jric_audit4_link.json) 的前两个分量只有两种情形。第一种是 \((2,2)\)，硬腿为 3，其余各外分母的 Schwinger 指数在分母含 3 时为 0，不含时为 \(-2\)。第二种是 \((-1,1)\)，硬腿为 2，分母含 2 时为 1，不含时为 0。两支分别出现 FFF 的 \(311+85\)、FFA 的 \(465+129\) 以及 FAA 的 \(418+120\) 个几何与射线组合。每个颜色独立计数。

圈参数中指数最小的掩码组成区间 I。由原始标签恢复硬腿和 I 后，把硬腿移到 3，若 I 在链尾则先作圈动量反向。齐次分子的选择条件为
\[
 \deg(s_{03},s_{13},s_{23},V_3)
 =1+|\bar I|+\#\{J\in E:3\in J\}.
\]
程序在三种颜色的 552 个原张量族上逐测量对比较，直接相同的共有 \(352+555+537=1444\) 组。用同一张量高斯平均再求其余各组的差，按颜色、圈链和测量对归并，得到 [56 组 2368 条标量差](../results/v20jric_audit4_scaleless.json)。[逐条检查](../src/v20jric_audit4_linkdiff.py) 表明它们全部满足 \(k=0\)，圈二次型只含内部 01 不变量，固定测量对后最多只有一个横向距离带非多项式幂。平移该距离的原点并展开多项式，所有项都只剩单一径向幂的无标度积分。故可直接用 [RV 标量表](../results/v20rvjet_scalar.jsonl.gz) 求同一组 Mellin 留数。

## 三个角端点的共同被积函数

令局部标签依次为 \((0,1,2),(1,0,2),(0,2,1)\)。每次把局部 01 距离定为 1，局部 02 距离的平方记作 \(t\)，局部 12 距离的平方为 \(z=1+t-2\sqrt t\cos\phi\)。每张图只抽取 \(t\to0\) 的留数。把 \(\xi=(X,Y,1)\) 和 \((s_{01},s_{02},s_{12})=(XY,Xt,Yz)\) 从局部顺序排回原顺序。记 \(S=1+X+Y,\ F=\sum s_{ij},\ d_{ij}=s_{ij}/(\xi_i\xi_j)\)。实际能量分数和内部不变量各为 \(\xi_i/S,s_{ij}/S^2\)。

圈链 N 有 m 个软掩码。设 \(\alpha_0=1\)，其余软参数取正半轴，写成
\[
 H=\sum_{\mu<m}\alpha_\mu,\quad
 G=\sum_{\mu<\nu<m}\alpha_\mu\alpha_\nu
     \sum_{\{i,j\}\subseteq N_\mu\triangle N_\nu}s_{ij},\quad
 L_j=\sum_{\mu<m}\alpha_\mu
     \sum_{\substack{i\in N_\mu\triangle N_{m+j}\\i<3}}\xi_i.
\]
对标量指标 \((u,k,v,w,A,\nu,\eta)\)，令 \(P\) 为对应的 CDR 多项式，\(d=(d_1,d_2)\) 为测量对，\(|\nu|,|\eta|\) 表示分量之和，\(\ell\) 表示 \(\eta\) 的长度。用 \(X,Y,t,\alpha_{\mu>0}\) 的对数测度和归一的 \(2+2b\) 维方位角平均，密度为
\[
\begin{aligned}
 &\frac{e^{-3\gamma_E b}\cos(\pi b)}{2(1+b)\Gamma(1+b)^2}
 P(4+2b)\Gamma(A-b)
 (XY)^{2+2b}t^{1+b}S^{-5-8b}
 \xi_{d_1}\xi_{d_2}d_{d_1d_2}^{-3b}\\
 &{}\times \prod_{i<j}s_{ij}^{u_{ij}}
 \prod_i \xi_i^{v_i}(S-\xi_i)^{-w_i}
 F^{-k}G^{b-A} H^{-m-|\nu|+2A+\ell+|\eta|-2b}
 \prod_{0<\mu<m}\alpha_\mu^{1+\nu_\mu}
 \prod_j L_j^{-1-\eta_j}.
\end{aligned}
\]
式中 \(S\) 的幂可由两个齐次关系
\(\sum u-k-A=-2\) 与 \(\sum v-\sum w-|\eta|-\ell=1\)
直接验证。角测度额外产生 \(1/\Gamma(1+b)\)，与[原点归一](v20rvjet.md)合并得到上式。

## 先合并分子，再选择极点面

[合并程序](../src/v20jric_audit4_sum.py) 对同一颜色和 N 通分，抽出 \(\Gamma(1-b)/b\) 后将剩余分子按 \(b^j(z-1)^n\) 展开。各行的圈 Gamma 比为
\[
 \frac{b\Gamma(A-b)}{\Gamma(1-b)}
 =
 \begin{cases}
 b\prod_{i=1}^{A-1}(i-b),& A\ge1,\\
 -1,&A=0,\\
 1/(1+b),&A=-1 .
 \end{cases}
\]
没有更小的 A。剩余参数个数 \(m+2\le6\)，每个参数轴至多贡献一个极点，故 \(j>3\) 不会进入四极。

[扇区程序](../src/v20jric_audit4_rad.py) 以正多项式 \(S,S-\xi_i,F,G,H,L_j,1+t\) 的共同 Newton 扇构造整数射线，并在 \(r_t\ge0\) 的半空间剖分。\(w_r(P)\) 记多项式 P 在射线 r 上的最小赋值。设测量对 d 恰是局部 02 时 \(\delta_d=1\)，其余为 0。扇区中各对数坐标的幂次写成 \(a_r+b s_r\)，其中
\[
 s_r=2r_X+2r_Y+(1-3\delta_d)r_t-8w_r(S)+w_r(G)-2w_r(H).
\]
整数 \(a_r\) 包括显式单项式的赋值、通分后各多项式的赋值乘其整数幂，以及 \(\lceil n/2\rceil r_t\)。最后一项来自 \((z-1)^n\) 的角平均。若 \(b^j\) 的分子可以贡献四极，至少有 \(3+j\) 根轴满足 \(a_r\le0\)。[留数程序](../src/v20jric_audit4_exp.py) 实际检查了每个候选组合 f，全部满足 \(\sum_{r\in f}r_t>0\)，且每根选中轴都有 \(s_r\ne0\)。因而选取三个角端点的互不相交小邻域就已穷尽四极，角形状的内部对这一阶不作贡献。

若 \(a_r<0\)，应在暴露出首项的各因子乘积上取联合 Taylor 系数，直到每根选中轴的整数幂恰为零。角平均用
\[
 \langle (z-1)^n\rangle_{b=0}
 =\sum_{\ell=0}^{\lfloor n/2\rfloor}
   \binom{n}{2\ell}\binom{2\ell}{\ell}t^{n-\ell}.
\]
令 V 为所选满维锥的射线矩阵，则每个四极项的雅可比及留数权为
\[
 \frac{|\det V|}{2\prod_{r\in f}s_r}.
\]
高于四极的候选只在 FAA 的 \(N=(0,1,7,15)\) 上出现。四个候选均有唯一的 \(a_r=-1\) 轴，其余取极轴中仍有 \(r_t>0\)。在其余取极轴上取首项后，程序对所有多项式检查该负幂轴的一阶系数均不存在。这使五极的联合 Taylor 系数对一般 b 恒为零，故四极上可用二维角平均和公共解析因子在零点的值。程序仍保留这四个候选中每一个少取一轴的组合。

## 剩余正象限积分及核验

取定 f 后，所有含 f 的锥投影至模去 \(\operatorname{span}f\) 的商空间。因为 \(\sum_{r\in f}r_t>0\)，沿 f 的相对内部方向移动可进入选定半空间，投影的各锥拼成完整的扇。取留数后 f 中每个对数坐标的幂都是零，故换另一组补充坐标只改变剩余的单项式变量与雅可比。于是每个 f 和分子项只保留第一次遇到的满维锥，补充坐标全部在正半轴积分。

[正象限积分](../src/v20jric_audit4_quot.py) 逐轴应用
\[
 \int_0^\infty x^{u-1}(A+Bx)^{-n}\,dx
 =\mathrm B(u,n-u)A^{u-n}B^{-u}
\]
且逐次核实 \(u>0,n-u>0\)。余维最多为三。唯一的例外仍来自 FAA 的 \(01715\)，约分后只余 \(-1/[32y^2(1+x)^4]\)。把 y 在 1 处分开，左半边解析延拓为 \(-1\)，右半边积分为 1，合计零。三色分别用了 103、329、481 个合并项。

[另一条路径](../src/v20jric_audit4_num.py) 逐锥保留原来的单位方体，分别有 146、614、1497 项。四个单独的 \(y^{-2}\) 幂先解析延拓为 \(-1\)。其余积分用每轴 16、24、32 点的 Gauss–Legendre 求积，[逐 N 比较](../results/v20jric_audit4_num.json)的最大绝对差小于 \(6.7\times 10^{-16}\)。两条路径共用了分子和面上的 Taylor 提取。数值结果只交叉核验积分与拼接，未给出严格误差界。

五线 \(013715\) 的各测量对结果为
\[
 \begin{array}{c|rrr}
 &12&02&01\\ \hline
 \mathrm{FFF}&3/4&-5/12&0\\
 \mathrm{FFA}&-29/72&3/8&13/72\\
 \mathrm{FAA}&1/72&-49/128&-83/1152
 \end{array}
\]
三列均为 \([b^{-4}]A_{3,\mathrm{RV}}\)。

## 额外检验

对五线的一号线收缩，另以[直接横向积分](../src/v20jric_audit4_i1.py)检验 FFF 的三个外掩码。写 \(X=x/r,Y=y/r,S=1+X+Y,U=X+Y,D_0=1+(1+a)U,L_Y=1+(1+a)Y\)，其中 \(a=\alpha_2/\alpha_3,\ d=\alpha_0/\alpha_3\)。无逆 Gram 的 12 测量上，横向高斯平均留下的非平凡核为
\[
 U^{-1}D_0^{2b} L_Y^{-3b}
 {}_2F_1\left(1,3b;1+b;\frac{X}{UL_Y}\right).
\]
02 测量交换 \(X,Y\)，01 测量则用 \(U^{-1-3b}D_0^{2b}\)。逆 Gram 项直接用[横向降维](v20jric_p.md)，这里没有额外 Euler 分母。余下的 d 轴使用
\[
 I_n=\int_0^\infty\frac{d^{b-1}(1+a+d)^{-2b-n}}{dS+a}\,dd,\qquad
 D_0 I_n=S I_{n-1}-(1+a)^{-b-n}\mathrm B(b,b+n).
\]
以 \(I_{-1}\) 的 Gauss 表示为初值。三个测量对合计后，
[3,9,11](../results/v20jric_audit4_i1_3_9_11.json)、
[3,10,11](../results/v20jric_audit4_i1_3_10_11.json) 和
[3,11](../results/v20jric_audit4_i1_3_11.json)
从 \(b^{-6}\) 到 \(b^1\) 的 24 个差量均严格为零。这项检验保留了原来的收缩分解，独立性限于其后的积分。

## 固定角的三阶极点和角积分有限部

以 \(d_{01}=1,\ d_{02}=D,\ d_{12}=E\) 固定形状。把上述扇区限制到 \(r_t=0\)，保留 D、E 的代数依赖，所有可能的三极面均为对数型。此处改用 \(K=16A_{3,\mathrm{RV}}\) 归一，测度取 \(d^2k/\pi\)，其中 \(D=k^2,E=(k-e)^2,e^2=1\)。[正象限积分](../src/v20jric_audit4_bulk2.py) 得到 [FFF](../results/v20jric_audit4_bulk2_FFF.json)、[FFA](../results/v20jric_audit4_bulk2_FFA.json)、[FAA](../results/v20jric_audit4_bulk2_FAA.json) 三色各 N 和各探测器的完整形状系数。FFF 合计为
\[
 g_{\rm FFF}(D,E)=-2/E+2/(DE).
\]
FFF 还用[原锥上的单位方体积分](../src/v20jric_audit4_bulk.py) 得到[相同的 15 个 N 小计](../results/v20jric_audit4_bulk.json)。其余两色含 \(D^{-2}\)、\(E^{-2}\) 和 \(D/E\) 等项，必须计入同一角端点上的一阶导数。

为定义真角有限部，在三个局部角图都挖去 \(t<\rho\)，在 \(\rho\to0\) 的渐近式取常数。对 \(D^u E^v\) 设 \(a=(-2-u-v,u,v)\)，分量对应原 01、02、12。局部小量 \(t\) 指数为 \(a_i\) 时，另一变量 z 的指数依次为 \(q_i=(v,v,u)_i\)。可用一个保齐次性的辅助调节计算真有限部。具体取 \(h=1+3\lambda\)，三个平方距离的幂同时平移 \(-2\lambda\)。由标准二点卷积，
\[
 \Gamma(h)\int\frac{d^{2h}k}{\pi^h}
 D^{u-2\lambda}E^{v-2\lambda}
 =\Gamma(h)\prod_{i=1}^3
 \frac{\Gamma(1+a_i+\lambda)}{\Gamma(-a_i+2\lambda)} .
\]
这样每个图的径向幂为 \(a_i+\lambda\)，角平均的首两项为
\[
 1+t (q_i-2\lambda)
 \left(1+\frac{q_i-2\lambda-1}{1+3\lambda}\right)+O(t^2).
\]
当 \(a_i=-2\) 时，须从卷积常数中扣除 t 项系数的导数 \(-q_i-3q_i^2\)。当 \(a_i=-1\) 时，首项是常数 1，没有导数修正。所有实际出现的幂型仅为下表的排列。

|幂型|卷积常数|真有限部|各图取 \(z=1,\ 0<t<1\) 的有限部之和|
|---|---:|---:|---:|
|\((-1,-1,0)\)|0|0|1|
|\((-2,0,0)\)|0|0|1|
|\((-2,-1,1)\)，在 \(-2\) 图有 \(q_i=1\)|\(-4\)|0|\(-1/2\)|
|\((-2,-1,1)\)，在 \(-2\) 图有 \(q_i=-1\)|\(-4\)|\(-2\)|\(-1/2\)|

若在每一图都以 \(z=1\) 的值加上 \(t(\partial_z+\partial_z^2)\) 近似角平均，近似有限部还要加
\(\sum_{a_i\ne-2}q_i^2/(a_i+2)\)。[角有限部表](../results/v20jric_audit4_fp.json) 按上述两种近似分别列出需加回的差额。在后一约定下，\(013715\) 的 FFF、FFA、FAA 三个差额依次为 \(17,-277/54,3029/216\)。该表只给出三极的角形状修正，还需各局部图上含 b 的端点展开才能得到完整三极。

## 三阶极点的独立数值核验

在 [五线的角导数程序](../src/v20rvjet_angular_audit.py) 中，\(z=1\) 处的角平均截断为
\[
 f(1)+t\left(f'(1)+\frac{f''(1)}{1+b}\right).
\]
[其余四组的程序](../src/v20jric_audit4_other.py) 保留同一角平均，把分子的 b 次数算到 m，以便检查所有可能的三极面。角平均的更高项从 \(t^2\) 开始，所有会给出三极及以上的负幂坐标至多需要一次补偿。对 \(F,G\) 求 z 导数后，\(F_z/F,G_z/G\) 在 \(z=1\) 介于 0 和 1 之间，不产生新的负幂。

若对数测度中的整数幂为 \(-1\)，[逐锥分部积分](../src/v20jric_audit4_other3.py) 使用
\[
 \int_0^1 x^{-2+bs}R(x)\,dx=
 \frac{\int_0^1 x^{-1+bs}R'(x)\,dx-R(1)}{1-bs}.
\]
两个负幂轴依次处理。剩下的对数极点在每个面上按
\(x^{-1+bs}=\delta(x)/(bs)+[1/x]_++O(b)\)
展开。四极面的分子与分母保留到一阶，三极面上还有一个未取留数的对数轴时减去它在零处的值。加回上述角有限部后，得到 [FFF](../results/v20jric_audit4_other_FFF.json)、[FFA](../results/v20jric_audit4_other_FFA.json)、[FAA](../results/v20jric_audit4_other_FAA.json) 的各 N 数值。

[合并程序](../src/v20jric_audit4_compare3.py) 把这些数与五线的 [FFF](../results/v20rvjet_angular_audit_FFF.json)、[FFA](../results/v20rvjet_angular_audit_FFA.json)、[FAA](../results/v20rvjet_angular_audit_FAA.json) 放在一起，[逐组比较](../results/v20jric_audit4_compare3.json)五个解析小计。两套求积的基准阶数为 15 和 23，含坐标对数时将各轴阶数加倍并对相应轴作八次幂替换。十五个小计的最大绝对差分别小于 \(6.2\times10^{-13}\) 和 \(3.1\times10^{-14}\)。对应解析表给出的总和为
\[
 [b^{-3}]K_{3q;3}=(0,-25/2,3092/15)_{\mathrm{FFF,FFA,FAA}}.
\]
这些精确值来自被核验的解析表。三极的直接扇区积分只作数值核验。

## 复算

从既有的 Mellin 射线、RV 张量表和标量表开始，先作映射和无标度检查，之后生成每个颜色的正象限与单位方体积分。文件名含 omit01715 的试算排除了一个拓扑，不参与最终表。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20jric_audit4_link.py
python src/v20jric_audit4_linkdiff.py
foreach ($color in 'FFF','FFA','FAA') {
    python src/v20jric_audit4_exp.py $color whole
    python src/v20jric_audit4_exp.py $color
}
python src/v20jric_audit4_quot.py FFF FFA FAA
python src/v20jric_audit4_num.py
python src/v20jric_audit4_i1.py
python src/v20jric_audit4_bulk.py
python src/v20jric_audit4_bulk2.py FFF FFA FAA
python src/v20jric_audit4_fp.py
python src/v20rvjet_angular_audit.py FFF FFA FAA
python src/v20jric_audit4_other3.py FFF FFA FAA
python src/v20jric_audit4_compare3.py
python tests/v20jric_audit4_test.py
~~~
