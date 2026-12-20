# 开角三阶系数的四个切口与全部负幂

采用 Born 分母、CDR、\(Q=\mu,\ a=\alpha_s/(2\pi),\ b=-\epsilon\)，输出开角 \(dz\) 密度。令
\[
 F=C_F,\quad N=C_A,\quad f=T_Fn_f,\quad \beta=(11N-4f)/3.
\]
[九角总表](../results/v20hardpole.json) 与 [CSV](../results/v20hardpole.csv) 按
\(F^3,F^2N,FN^2,F^2f,FNf,Ff^2,\kappa\) 剥色，另给五味三色的加权和。各行均按 \(b^{-4},b^{-3},b^{-2},b^{-1}\) 读取。改用 \(\epsilon\) 时奇数列反号。RR 是五体树，RV 是四体**裸**一圈干涉，UV 是它的耦合反项，VV 是含自身耦合反项的三体双虚。以下所有等式只取负幂，未计算接触项或各切口的常数。

## 1　分别求出四个切口

记 \({\cal L}\) 为[三体测量](v20vv.md)连同全维树 \(FT_3(b)\) 与相空间。以 \(\mathcal R,\mathcal V\) 表示[五体未分辨投影](v20ang.md)的 rr3 和[一圈实虚投影](v20virt.md)的 soft + collinear − overlap。两者都已乘 \(b^4\)，且剥去 \({\cal L}\)。单态无此三体投影。定义
\[
 G=F^2G_F+FN G_A,\quad Q=FfD_q+F(F-N/2)E_0,\quad
 g_j=e^{j\gamma_E b}\Gamma(1+jb),\quad k=1/g_1 .
\]
[四体树](v20four_uv.md)提供 \(G,Q\)，[六边插入](v20fourw.md)提供含单态的 \(W=\sum_{i<j}\int{\cal E}_z\,s_{ij}^b{\cal C}_{ij}\)。以下 \(q,g,p\) 依次是夸克、胶子和次级对的 22 劈裂矩。置 \(B_{22}=\mathrm B(1+2b,1+2b)\)，则
\[
 q=B_{22}(1+5b/2+b^2/2),\quad
 g=B_{22}\left(1+2b+\frac{b(1+2b)}{2(3+4b)}\right),\quad
 p=b B_{22}\left(1-\frac{1+2b}{(1+b)(3+4b)}\right).
\]
记 \((l_F,l_N,l_f)=2k(q-g_2,g-g_2,p)/b\)，定义
\[
 I'_4=\frac{g_1 W}{b^2}
    +\frac{(F l_F+N l_N+f l_f)G+2F l_F Q}{b}.
\]
各项可分开计算，
\[
 \boxed{\begin{aligned}
 \mathrm{RR}&\doteq b^{-4}{\cal L}[\mathcal R]+I'_4,\\
 \mathrm{RV}&\doteq b^{-4}{\cal L}[\mathcal V]-I'_4-\beta(G+Q)/b,\\
 \mathrm{UV}&=\beta(G+Q)/b,\\
 \mathrm{VV}&\doteq\text{[v20vv 的四个负幂]} .
 \end{aligned}}
\]
\(\doteq\) 指 Laurent 主部相等。使用 \(W\) 至 \(b^1\)，四体树至 \(b^0\)，\(l_i\) 至 \(b^2\)。[精确系数](../results/v20hardpole_exact.json)中的 rate_new 保存了三个 \(l_i\)。这些公式给出任意开角的有限 GPL 表示，数表使用九个已求出的角度。若取新角度可调用 [three](../src/v20hardpole.py) 计算两个三体项，再用 assemble 合入该点的四体与 VV 数据。

[三体 GPL 生成器](../src/v20hardpole_build.py) 从[局域核](../results/v20virt.json)的 rr3 和单独的 soft、collinear、overlap 读取两套系数。恢复 \(T_3(b)\)、一圈硬函数相对树的分母，以及
\(\exp(-\gamma_E b)(s_{qg}s_{\bar q g}s_{q\bar q})^b/\Gamma(1+b)\)。在 \(b^{-1}\) 处用到一圈硬函数的一次项。交换六个测量置换后分部积分，所得[有理表](../results/v20hardpole_gpl.json.gz)有 34 个非零块，967 个有理前因子，最高权四。两套三体项的生成均不读 VV 投影值。已匹配的三体有限表不参与这里的重组。

## 2　直接检查裸 RV 的前三个极点

可在四体只剩三条硬腿时，直接把裸实虚因子化，绕开 \(I'_4\)。使用与[一圈软、共线流](v20virt.md)相同的原始核，先在各偶极取单位 Sudakov 盒，再减软共线交面。以 \(H,A,B\) 表示三条硬边的对数，
\[
 S=2F+N,\quad U_j=(2F-N)e^{jbH}+N(e^{jbA}+e^{jbB}),
 \quad L=(2F-N)H+N(A+B).
\]
设 \(h_0=Fh_F+Nh_A\) 为零阶有限一圈硬部除以树。裸三体一圈和四体树的法向积分分别为
\[
 V_b=-S+b(3F-L)+b^2h_0,\qquad
 P_G=k(U_1+2Fq+Ng-S),\quad P_D=kfp.
\]
这里 \(V_b\) 的单极已剔除三体耦合反项。再取一圈劈裂矩 \(Q_1,G_1,P_1\)，其定义见上述一圈流。软流两法向幂翻倍给 \(1/4\)，交面用 \(U_2\to S\)，共线虚度积分给 \(1/2\)。合并后
\[
 K=V_b(P_G+P_D)+k\Lambda\left\{
  \frac{N g_1g_{-1}}4(S-U_2)+\frac{2Q_1+G_1+P_1}2\right\},\quad
 \Lambda=\frac{g_1^2g_{-1}\cos(\pi b)}{g_2}.
\]
只需 \(K\bmod b^3\)。它的头两项为
\[
 \begin{aligned}
 K_0&=-S^2-NS/4,\\
 K_1&=-S(2L-6F-\beta/2)-NL/2+3FN/2+11N^2/12+(N-2F)f/3 .
 \end{aligned}
\]
没有显式圈极点高于二阶，故这两项给出全部四、三极。对这两阶，[精确表的 elementary 字段](../results/v20hardpole_exact.json)还给出四个切口全部颜色只含对数和二重多对数的显式结果。以 [v17](v17check.md) 的四个角函数 \(t,q,h,g\) 为基，这里 q 表示全维树的 \(\epsilon\) 导数的角投影。对剥下树后的系数 \(u+b(v_0+v_H H+v_A(A+B))\)，两阶结果为 \(ut,\ u(h+g-q)+v_0t+v_Hh+v_Ag\)。RR 取两腿积分，RV 取上式，UV 取 \((0,\beta S)\)，VV 取 \((S^2/2,S(L-3F-\beta/2)-3S\beta/8)\)。四项在此基底上逐色严格相消。

对已扣去法向投影的四体余差，二极只需固定四体的 Catani 双极。该极点在双胶和四夸克末态上分别乘 \(-(2F+2N)\) 和 \(-4F\)。这两个系数不依赖运动学，在扣去软、共线及交面后，可以对有限的四体树差取四维极限。故还要加
\[
 -\frac1{b^2}\,[b^0]\left[
 (2F+2N)\left(G-{\cal L}[P_G]/b^2\right)
 +4F\left(Q-{\cal L}[P_D]/b^2\right)\right].
\]
不直接对未扣投影的四体积分作逐点展开。

用[独立 NLO 谱](../src/nlo.py)的三色 \(B_{FF},B_{FA},B_{Ff}\) 和同味交换 \(X\) 替代这个有限差。把三体一圈与 \(P_G,P_D\) 相加后，四维的系数为
\[
 J_F=h_F+H^2+13-9\zeta_2,\quad
 J_N=h_A+(A^2+B^2-H^2)/2+67/9-9\zeta_2/2,\quad
 J_f=-23/9.
\]
所以 \(b^{-4}\) 到 \(b^{-2}\) 的整条核可用
\[
 b^{-4}{\cal L}\!\left[K+b^2\{(2F+2N)(FJ_F+NJ_N)+4FfJ_f\}\right]
 -b^{-2}\big(2B_{FF}-4X,2(B_{FF}+B_{FA}+3X),2(B_{FA}-X),4B_{Ff},0,0,0\big)
\]
表示，最后一个向量按剥色读取。[直接投影程序](../src/v20hardpole_rv.py)用另一套一圈天线表示，并对三体作双指数求积。[核及结果](../results/v20hardpole_rv.json)未读 W、四体树数据、RR、VV 或四体插入。它与主表共享未分辨因子化输入，可以检验投影、UV 分配、四体积分和插入符号。单极还含四体有限差的维数导数及色关联角对数，不能从这个双极检查推出。

## 3　换成两腿连通方案核对单极

[早期两腿法](v12pair.md)分别从包容夸、胶切口与尺度变换构造了 \(\mathcal R_o,\mathcal V_o\)，使用[旧插入](v11recoil.md) \(I_4\)。旧式中的 RV 已经加过 UV。令 \(l_i^o\) 为旧共线系数，\(\delta l_i=l_i-l_i^o\)。从 Beta 矩直接得到 \(\delta l_i=O(b)\) 和 \(g_1-k=\zeta_2b^2-2\zeta_3b^3/3+O(b^4)\)。因此换算只需 W 和四体树的最高两极。继续剥去三体测量及树，记 \(c=-3F-11N/6\)，
\[
 W_*=S^2+b\left[2SL+c(S+N/2)+\frac{2f}{3}(S+(2F-N)/2)\right],\quad
 G_*=S+b(L+c),\quad D_*=2fb/3.
\]
由嵌套软共线面，\(b^4(I'_4-I_4)\) 在三体上的投影至三次为
\[
 \Delta=(g_1-k)W_*+
 b[(F\delta l_F+N\delta l_N+f\delta l_f)G_*+2F\delta l_F D_*].
\]
[符号检验](../tests/v20hardpole_exact.py)保持 \(H,A,B,h_F,h_A,h_{F,1},h_{A,1}\) 独立，在旧系数中同时变换 \(\epsilon=-b\) 和一圈硬部的一次项，逐色验证
\(\mathcal R=\mathcal R_o-\Delta,\ \mathcal V=\mathcal V_o+\Delta \pmod{b^4}\)。
两个切口共 48 个标量恒等式。这个检验不使用三切相消。进一步用[实四维网格](v20four.md)的 \(W,G,Q\) 和旧方案的[三体直接求积](../results/v12angles.json)重新拼出三个切口的单极，以检查对 GPL 四体积分的依赖。两条路径仍共享底层振幅及色算符。

## 4　证据范围与复算

|对象|实际输入和证据|
|---|---|
|RR|软、共线与三共线因子化。以 \(g_1W/b^2+D-O+\mathcal A\) 再算，使用 [D、O](../results/v19insert.json) 和 [pole_nlo](../results/v20angpoints.json)，此对照共享 W。另有[原始五体迹](../results/v17audit.json)核对纯色四极、含一个 f 的三极。|
|RV|一圈软、共线因子化与四体插入。前三极有第 2 节的另一条路径，单极有第 3 节的方案换算和网格检查。\(Ff^2\) 另有[裸四体直接积分](../results/v20hardff_raw.json)。|
|UV|未插入四体全维树直接作角积分后乘 \(\beta/b\)。再次读取同一归档的 UV 列仅检查色投影。|
|VV|[三体振幅与红外算符](v20vv.md)的全角 GPL，已含自身的三体耦合反项。|
|单态、零色|RR 无 \(Ff^2\)。S 仅有四、五体跨线单极，符号相反，独立[方位积分](singlet_pole.md)核对其共同系数。对 W 只将这些结构零置零，保留原始数值残差。|

各切口未用总和相消反解。相反，按上述定义 \(I'_4\) 和 UV 在总和中代数消掉，所以求和残差只检验两个三体投影与 VV 的关系，对 W 和四体树没有约束力。九角表保存的额外数位用于复算。W 和四体树 GPL 的局部级数没有传播到最终系数的严格误差界。

所有颜色和九个角度取最大值，除明确写绝对差者外，差值均按 \(1+|\mathrm{ref}|\) 缩放。

|对照|最大差|
|---|---:|
|RR 对原始五体最高非零极点，前五色|\(1.17\times10^{-18}\)|
|RR 对 \(g_1W/b^2+D-O+\mathcal A\)，全部负幂|\(1.88\times10^{-10}\)|
|全部切口对对数和二重多对数公式，四、三极|\(1.17\times10^{-18}\)|
|裸 RV 直接投影，四、三极|\(6.35\times10^{-19}\)|
|裸 RV 直接投影，二极|\(1.21\times10^{-11}\)|
|独立四体网格及旧投影，RR 单极|\(1.80\times10^{-4}\)|
|同一网格及旧投影，裸 RV 单极|\(7.57\times10^{-5}\)|
|单态跨线方位积分|\(9.68\times10^{-7}\)|
|裸 \(Ff^2\) 实虚直接积分，二、单极|\(4.29\times10^{-11}\)|
|四切口之和，绝对差|\(1.01\times10^{-31}\)|

表中数值向上取整。按以下顺序复算会覆盖本节对应的派生表。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20hardpole_build.py
python src/v20hardpole_rv.py
python tests/v20hardpole_exact.py --save
python tests/v20hardpole_check.py --save
python tests/v20hardpole_check.py --verify-table
~~~
