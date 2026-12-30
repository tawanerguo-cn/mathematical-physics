# 三体最小连通方案与积分天线之间的有限转换

沿用[转换表](conventions.md)。CDR，Born 归一，\(\mu=Q\)，\(a=\alpha_s/(2\pi)\)，开角 \(dz\)，每一无序对权 \(x_ix_j/2\)。记 \(F=C_F,C=C_A=N,f=T_Fn_f=n/2\)。下文用 \(\xi\) 表示 EEC 角变量，以免与对数 \(z\) 混淆。用下标 ant 表示 [v5cp](v5cp.md)、[v5dp](v5dp.md) 约定的积分天线，用 min 表示 [v12pair 第五节](v12pair.md) 的最小连通方案。设 \({\cal R}\) 为配套的四、五体减后有限项之和，则
\[
 \Delta=C_{3,\rm ant}-C_{3,\rm min},\qquad
 {\cal R}_{\rm min}={\cal R}_{\rm ant}+\Delta .
\]
所以手里若有 min 三体和 ant 两个余项，应把 \(\Delta\) 加一次。若三体已用 ant，则不再加。这个等式要求两套减项各自与局域计算配套。同一方案中四体插入在两切之间完全抵消。此转换对四、五体之和成立，并不单独指定各切的有限重分配。

## 1. 三体不变量上的恒等式

令 \(Y=s_{13}/Q^2,\ Z=s_{23}/Q^2,\ W=s_{12}/Q^2=1-Y-Z\)，小写 \(y,z,w\) 为各自自然对数。三体树 \(T_0=Y/Z+Z/Y+2W/(YZ)\)。先剥去最外 \(F\) 和全维树。设一圈干涉为 \(q+h(\epsilon)\)，其中 q 只有负幂，\(h(\epsilon)=h+\epsilon h_1+\epsilon^2h_2+\cdots\)。本项目 [ibp_vv.hard](../src/ibp_vv.py) 的 \(h_F,h_g\) 已乘树，故
\[
 h=F h_F/T_0+C h_g/T_0=N h_N+h_E/N,\qquad
 h_N=(h_g+h_F/2)/T_0,\quad h_E=-h_F/(2T_0).
\]
这使用 \(N^{-1}=C-2F\)。[程序](../src/v13scheme.py) 投影时由 v5dp.hard 的对数及实二重对数求 \(h_N,h_E\)，另用一圈泡、盒实现检查五个相点，54 位算术最大绝对差低于 \(8\times10^{-54}\)。

第一条推导只比较积分反项。写 \(I=-q+i_0+O(\epsilon)\)，\(S=2F+C\)，\(\rho_j=C(y^j+z^j)+(2F-C)w^j\)。从 v12 的 Euler 比与正规劈裂积分直接提取
\[
 i_0=\rho_2/2+7F+67 C/18-10 f/9-5\pi^2 S/12.
\]
在[原连通表](../results/v12pair.json) 中取 \(D_r,D_v\) 各自的负幂，验证 \(D_r+D_v=-L_2\)，这里 \(L_2\) 是两圈红外重整化对数的负幂。于是最小三体插入到常数为
\[
 K_{\rm min}=D_r+D_v-I^2/2+I(q+h(\epsilon)+I)
 =-L_2+\frac{i_0^2-q^2}{2}+(i_0-q)h(\epsilon)+O(\epsilon).
\]
正次幂的 I 在平方项中仅通过 \((I+q)^2\) 出现，故不贡献常数。保留 \(h_1,h_2\) 到相减之后。从 v5cp.insertion 和 v5dp.insertion 重建六层 \(K_{\rm ant}\)，按 \(N^2,1,N^{-2},Nn,n/N,n^2\) 组成色多项式。结果 \(K_{\rm ant}-K_{\rm min}\) 的四极至单极各自为零，常数不含 \(h_1,h_2\)。故公共相空间与树的正次幂全消，只须乘回 \(T_0\)。

第二条推导直接用 v5cp、v5dp 存档中已加 VV 算符的 sum 行 \(P_{\rm ant}\)，和 v12 的紧凑式作差。沿用 [ibp_raw](../src/ibp_raw.py) 的 \(D_0,X_0\)，得到
\[
 \delta=[K_{\rm ant}-K_{\rm min}]_0
 =P_{\rm ant}-X_0-\tfrac12(i_0^2-D_0^2)-(i_0+D_0)h .
\]
两条路线对三个独立对数和任意 \(h_N,h_E\) 逐色恒等。共同的 Catani 20、11 有限余项从未进入 \(\delta\)。其硬部系数还满足单次插入差的独立检验
\[
 \delta=P+\delta i\,h,\qquad
 \delta i=F(5/2-3w-\pi^2/3)
 +C(103/36+3w/2-5(y+z)/3-\pi^2/6)
 +f((y+z)/3-8/9).
\]
这里 P 只含最高三次的对数多项式、\(\pi^2,\pi^4,\zeta_3\)。[机读式](../results/v13scheme.json) 中 exact.scalar_per_tree 为 P 的六层，delta_per_tree_AF 为含硬部的六层，delta_per_tree 为换到项目六色后的结果，均待乘 \(T_0\)。色层 \((A,B,C',D,E,F')\) 到剥色 \(FFF,FFA,FAA,FFf,FAf,Fff\) 的映射是
\[
 (4C',-2B-4C',A+B+C',-4E,2(D+E),4F').
\]
从 reference_vv.csv 接口读取时还须先乘 2。上式中的撇只用于区分层名和 Casimir。

## 2. 角投影

按 \(x_i=t,\ x_j=(1-t)/(1-\xi t)\) 消去 delta。交换两个探测器把射线折到 \(t\le t_*=(1+\sqrt{1-\xi})^{-1}\)，互换前后的测量和 Jacobian 对等。再利用 \(Y,Z\) 的交换对称。令 \(D=1-\xi t,\ (i,j,k)=(\xi t x_j,(1-\xi)t/D,1-t)\)，则每色
\[
 \Delta(\xi)=2\int_0^{t_*}dt\ \frac{(t x_j)^2}{2D}
 \sum_{(Y,Z,W)=(j,k,i),(i,k,j),(i,j,k)}
 T_0\,\delta(Y,Z,W) .
\]
外面的 2 表示折叠后的双重路由，与无序对权中的 \(1/2\) 作用不同。物理内部 \(Y,Z,W>0\)，所有对数与 \(\operatorname{Li}_2(1-Y)\) 等取实支。在 \(t\to0\) 时树至多 \(O(t^{-2})\)，一圈硬干涉同阶至多乘对数平方，可直接从 v5dp.hard 的有理分母逐项界定。乘测量后至多三次对数，积分收敛。另一端为非退化内部点。这里没有取 \(\xi=0,1\) 的极限。

用 \(t=t_*v^6\) 后作 72、112 点 Gauss–Legendre 积分，工作精度 36、46 位。九角各六色用 \(1+|\Delta|\) 缩放，两网格最大差 \(3.81\times10^{-15}\) 以内。独立投影对照如下。

|参照计算|最大绝对差|最大缩放差|
|---|---:|---:|
|[Fortran 全三体 r8_32](../results/reference_vv.csv) 减 [v12 三体](../results/v12finite.json)|\(1.85\times10^{-11}\)|\(7.40\times10^{-14}\)|
|仅 r8_32_FR 减去 v12 三体剔除 [Catani 余项](../results/ibp_raw.json) 的部分|\(5.44\times10^{-12}\)|\(3.29\times10^{-14}\)|

两项对照共用旧表与物理输入，检查不同的实现、投影和归一。网格差是观测值。以 \(\xi=1/2\) 为例，六色 \(\Delta\) 为 \((9.632589,-16.193758,248.242956,-22.356649,-257.859579,41.299622)\)。在 \(N=3,n_f=5\) 下加色得到 \(581.586415\)。该值只用于方案转换。

## 3. Fff 闭式和独立加权矩

除全维树后，Fff 经 UV 重整化、尚未加减除项的三体 VV 是耦合重整化产生的纯极点 \(4/(9\epsilon^2)\)。故该列最小方案三体仅来自 \(i_0^2/2\)，得
\[
 C_{3,\rm min}^{Fff}(\xi)=\frac{50}{81}\frac{A(\xi)}{C_F},\qquad
 \delta_{Fff}=\frac29(y^2+z^2)-\frac43(y+z)-\frac{4\pi^2}{27}+\frac{314}{81}.
\]
在九角将旧的[四体泡及一次 UV](../results/v12ledger.json) 算出的最小余项，与既有精确总谱减天线三体再加 \(\Delta\) 对照。后者用总谱反推天线余项，所以只检查组装方向，未独立完成局域四体计算。

另用 \(\xi(1-\xi)\) 加权直接积 Dalitz 区域。三对求和给 \(YZW/[(1-Y)(1-Z)(Y+Z)]\)。乘 \(T_0\) 后先对 \(0<Z<1-Y\) 作有理积分得到
\[
 B(Y)=-\frac{Y+3}{2}+\left(-Y+4+\frac{2}{Y-1}-\frac4{Y+1}\right)\ln Y .
\]
以几何级数积两项简单极点，令 \(M_j=\int_0^1 B(Y)\ln^jY\,dY\)，前三个值为
\[
 \left(\frac{2\pi^2}3-\frac{11}2,\ \frac{75}8-10\zeta_3,\ \frac{11\pi^4}{30}-\frac{107}4\right).
\]
利用 \(Y\leftrightarrow Z\) 对称性，转换矩即
\[
 (314/81-4\pi^2/27)M_0-8M_1/3+4M_2/9
 =-\frac{4715}{81}+\frac{26\pi^4}{405}+\frac{80\zeta_3}{3}+\frac{826\pi^2}{243}.
\]
数值为 \(13.64692916833094\)。加最小三体矩 \(50M_0/81\) 得天线三体矩 \(14.313433037091996\)，与[旧 GPL 的 F 层](../results/amplitude_qqg_ns_weight.json)乘 8 之差低于 \(2.7\times10^{-39}\)，与[独立 Fortran 矩](../results/reference_vv_moments.csv)的 r8、24、8、4、无切、k=0 行 VV_Cff 除 2 之差低于 \(7.28\times10^{-9}\)。[总矩](../results/moments_exact.json) 的 C 参数归一须除 6。

## 4. 复算与边界

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v13scheme.py
python tests/v13scheme_test.py
~~~

代码入口 angle 求任意开角的转换积分，默认网格针对内部点，靠端点须加密。此处已获得一般三体不变量的精确转换和开角单积分表示。没有完成一般角的闭式积分、其余五列四五体有限余项、局域交叠验证或单态转换。即使三体恒等式成立，也不能据此判定任何给定的局域减项在联合极限可积。

## 5. 任意开角的收敛解析级数与截断控制

本节把上一节的单积分进一步做完，输出不需要角求积的级数。只求三体转换差。令 \(a=\xi\)（仅本节），\(D=1-at,\ V=1-t,\ Q=1-2at+at^2,\ t_*=(1+\sqrt{1-a})^{-1}\)。折叠后 \(0<t<t_*\)，三边为 \(i=atV/D,\ j=(1-a)t/D,\ k=V\)。\(Y,Z,W\) 依次取 \((j,k,i),(i,k,j),(i,j,k)\)。使用乘去公共树分母的三个输入
\(t^2 T_0,t^2 T_0 h_N,t^2 T_0 h_E\)。每个分母 X 或 \(1-X\) 都配一个 t 并消去可去奇点，三种 \(t/(1-X)\) 分别为 \(tD/Q,tD/V,1\)。测量 Jacobian 剩 \(V^2/D^3\)。置 \(L=\ln t\)。若 \(X=tU\)，记 \(A=\ln(1-X)\)，则
\[
 \mathrm{Li}_2(1-X)=\zeta_2-LA-\mathfrak I(A'\ln U)+\mathfrak I(A/t).
\]
\(\mathfrak I\) 是幂级数项 \(t^n\mapsto t^{n+1}/(n+1)\)。由微分及 t 趋零的边界即证。余下的 k 边用 \(\sum_{n\ge1}t^n/n^2\)。对数按 t 从零向正实延拓。转换多项式至多为 L 的三次，故在 \(L=0,1,-1,2\) 四点代数取系数。令含 Jacobian 的总和为 \(\sum c_{nj}t^n L^j\)。任意 \(0<\xi<1\) 有
\[
 \Delta(\xi)=\sum_{n=0}^\infty\sum_{j=0}^3 c_{nj}\,t_*^{n+1}
 \sum_{m=0}^j\frac{(-1)^m j!\ln^{j-m}t_*}{(j-m)!(n+1)^{m+1}}.
\]
V,D 的零点模至少为 1，Q 的两根模为 \(1/\sqrt a\)。因此四个解析系数函数在单位盘中无奇点，闭区间内可逐项积分（至多乘可积的三次对数）。

给出一个宽松的尾界。取 \(\rho=(1+t_*)/2,\ d=1-\rho,\ m=a(1-a)\)，
\[
 K=16+\frac4{m d^2}+\frac{6(1-\ln m-2\ln d)}d,\qquad M=10^8 K^{10}.
\]
在 \(|t|=\rho\)，用关于 L 的系数绝对值和作范数。每条边、\(t/X,t/(1-X)\)、各对数、\(\pi^2,\zeta_3\) 均低于 K。二重对数也满足此界，因为 A 最多有三个单位盘外根对应的对数（含极点），\(|A'|,|A/t|\le3/d,\ |\ln U|\le-\ln m-2\ln d\)。于是三个输入的界为 \(4K^4,200K^6,200K^6\)，由 v5dp.hard 逐项三角不等式即得。程序核对有理系数绝对和小于 \(10^4\)，每项只乘一个输入，树项至多再乘三个基本量，硬项至多再乘一个。三个路由各有不超过 \(4K^3\) 的剩余 Jacobian，故 M 足够。Cauchy 界给 n 从 N 开始的**绝对**尾差不超过
\[
 \frac{M t_*(t_*/\rho)^N}{1-t_*/\rho}
 \sum_{j=0}^3\sum_{m=0}^j
 \frac{j!|\ln t_*|^{j-m}}{(j-m)!(N+1)^{m+1}} .
\]
[实现](../src/v13series.py) 以 224 bit 的 Arb 球运算作级数，并在有限和之后再加入尾界。[九角结果](../results/v13series.json) 同独立 Gauss 求积对比。输入解释为给定十进制角。界只对传入的解析表达式有效，不包含振幅来源、减除选择或物理谱的系统误差。取极端角时须加大精度及长度，方法不提供分布端点。

~~~bash
python src/v13series.py
python -c "from v13series import solve; print(solve('0.37')[2])"
~~~

实现细节与失败记录。对 Q 直接在 Arb 中做多项式除法，在 \(\xi=.9,N=931\) 曾得到 \(10^{140}\) 量级半径。修正为 \(w=\sqrt{\xi}\exp(i\arccos\sqrt{\xi})\)，显式用
\([t^j]\ln Q=-2\Re w^j/j\)（\(j\ge1\)）和 \([t^j]Q^{-1}=\Im w^{j+1}/\Im w\)。D、V 也用几何级数。代码中的截断界由 Arb 直接核验，选 N 时的双精度初值不参与验收。
