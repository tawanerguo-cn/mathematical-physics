# 五体 FFF 三胶子切口的 C 参数矩

[结果表](../results/v20cmpure.json)给出的三种坐标等权均值为
\[
 \boxed{\displaystyle 6\int_0^1z(1-z)H_5^{3g}(z)\,dz\simeq -162.787 .}
\]
Sobol 独立扰动的合并标准误为 0.014，三种坐标的均值极差为 0.042，四体反项最后两档相差 0.00015。这些量用于诊断数值稳定性，没有给出严格误差界。下文将总和化为一个没有测量 delta、无需红外截断的有限积分，加上已知的三体和四体调节矩。有限积分仍然作数值求积。

取 \(a_s=\alpha_s(Q)/(2\pi)\) 和 Born 归一。本文计算剥去 \(C_F^3\) 后的 \(6\int_0^1z(1-z)H_5^{3g}(z)\,dz\)，包括 [五体 Abelian 方案](v20pure.md) 的软、角反项。四夸克同味干涉、四体和三体匹配项另计。以下 \(R,G_j,L_j\) 也都已经乘 C，沿用该方案的辅助参数 \(\nu\)。

## 相空间上直接求 C

采用[双行旋量](v20purespin.md)，两行分别定标成单位向量。于是
\[
 A=1-\sum_{i=0}^2 u_i,\qquad B=1-\sum_{i=0}^2v_i,\qquad
 Z=\sum_i\sqrt{u_i v_i}e^{i\phi_i},\qquad
 Q=\sum_i\lambda_i\lambda_i^\dagger=\begin{pmatrix}1&\bar Z\\ Z&1\end{pmatrix}.
\]
在 \(Q\) 的和中还要包括夸克和反夸克两列。记 \(s_{ij}=|\det(\lambda_i,\lambda_j)|^2,\ D=\det Q=\sum_{i<j}s_{ij},\ E_i=\lambda_i^\dagger\operatorname{adj}(Q)\lambda_i=\sum_{j\ne i}s_{ij}\)。角为 \(D s_{ij}/(E_i E_j)\)，归一能量为 \(E_i/D\)。因此直接积掉所有测量的 delta 函数后有
\[
 C=3\sum_{i<j}\frac{s_{ij}}D\left(1-\frac{D s_{ij}}{E_i E_j}\right)
   =\frac3D\sum_{i<j}\frac{s_{ij}|\lambda_i^\dagger\operatorname{adj}(Q)\lambda_j|^2}{E_i E_j}.
\]
其中第二式由二阶行列式恒等式得到。数值计算使用第二式，且 \(D\) 用正项求和。

每行射影测度分别为 \(\prod_i d\log u_i/A,\ \prod_i d\log v_i/B\)，两个单纯形均取全域。固定 \(\phi_0=0\)，其余两个方位取归一的圆周测度。对 \(m\) 个胶子的剥色树写
\[
 F_m=\frac{C\,N_m}{AB D^3},\qquad
 N_m=\frac{AB}{m!}\sum_{\lambda\in\{+,-\}^m}\mathcal W_\lambda.
\]
这里 \(\mathcal W_\lambda\) 是[式 (2) 的守恒流平方](v20purespin.md)。特别地，只有一条胶子 \(k\) 时，取 \(X=1-u_k,\ Y=1-v_k\)，
\[
 F_1(k)= \frac{(X^2+Y^2)6 X Y u_kv_k}{(Xv_k+Yu_k)(1-u_kv_k)^3}.
\]
每个 \(F_m\) 使用当前保留的各列重新计算 \(A,B,D\)。原始实图的积分核为
\[
 F_3 D^{-3\nu}\prod_{i=0}^2(u_iv_i)^\nu\,
 \prod_i d\log u_i\,d\log v_i\,\frac{d\phi_1d\phi_2}{(2\pi)^2}.
\]

## 沿六个原坐标作局部减法

令 \(P(r)=1+(1-r)^2\)。当 \(u_i=0\) 时，胶子与反夸克共线，探测权按能量相加，母腿下行分数是 \(B+v_i\)。由单共线因子化，
\[
 F_3|_{u_i=0}=\tfrac13P(v_i/(B+v_i))F_2(\hat i).
\]
\(\hat i\) 表示删去胶子 \(i\)，将两个分量还给各自费米端。\(v_i=0\) 的投影交换两行，两个投影的交点对应软胶子。记
\[
 S_i=\tfrac13\left[P(u_i/(A+u_i))+P(v_i/(B+v_i))-2\right]F_2(\hat i).
\]
对于不同的 \(i,j\)，令 \(k\) 是第三条胶子，\(X=1-u_k,\ Y=1-v_k\)，
\[
 r=u_i/X,\quad s=u_j/X,\quad y=v_i/Y,\quad z=v_j/Y,\quad
 t=r/(r+s),\quad \psi=\phi_i-\phi_j.
\]
设 \(x=1-y-z,\ L=1-z,\ M=1-y,\ g=x+|\sqrt{zt}-e^{i\psi}\sqrt{y(1-t)}|^2\)。两条上行分量 \(u_i,u_j\) 同时趋零时，簇内三条质量比中的两条是 \(a=xt/g,\ b=x(1-t)/g\)。把它们代入[有标号 qgg 劈裂核](v20puretri.md)，约去外腿因子之后，得到
\[
 D_t(y,z)=1+x^2+\frac{t(xL+M^3)+(1-t)(xM+L^3)}g
        -xyz\frac{t^2+(1-t)^2}{g^2}.
\]
两个有序极限分别为 \(O_0=P(y/L)P(z),\ O_1=P(z/M)P(y)\)。定义
\(B_u=D_t(y,z)-O_0-O_1\)，\(B_v\) 交换 \((r,s)\leftrightarrow(y,z)\)。设
\[
 T_{ij}=\frac{F_1(k)}6
 \left[B_u+B_v+4-(P(y)-2)(P(s)-2)-(P(z)-2)(P(r)-2)\right].
\]
从而需要的唯一全维积分为
\[
 \boxed{\ I=\int \left(F_3-\sum_i S_i-\sum_{i<j}T_{ij}\right)
      \prod_i d\log u_i\,d\log v_i\,
      \frac{d\phi_1d\phi_2}{(2\pi)^2}\ }. \tag{1}
\]

用同一完整单纯形作为三类项的定义域。可按单轴和双轴分别核对上式。在 \(u_i=0\) 时 \(F_3=S_i\)，\(B_u=-O_1,\ B_v=-2P(s)\)，因此 \(T_{ij}=-S_j\)。未涉及 \(i\) 的 \(T\) 项只剩零 C 测量。\(u_i,u_j\to0\) 且比值固定时，\(S_i,S_j\) 恢复 \(O_0,O_1\)，\(T_{ij}\) 恢复余下的 \(B_u\)。两行各有一个零分量的极限与以上恒等式相容。更高交点只要三条胶子均已被压在两个方向上，C 就为零。原始两个费米端同时变软对应另一类可积分端点，和单坐标投射有别。评价减差时，每个投影都先用留存列的 \(D\) 构造 \(D^{-3\nu}\)，其余 \((\prod u_i v_i)^\nu\) 始终不变。因投影相合，作差后的常数项可直接取 \(\nu=0\)。代码没有沿角或能量轴切掉任何区间。

## 全部积分投影

用 \(q_{ij}=\nu\int_0^1d\lambda\,\lambda^{j\nu-1}(1-\lambda)^{i\nu}P(\lambda)\)，以及
\(Y_\nu=\Gamma(1+\nu)^2/\Gamma(1+2\nu)\)。对每个 \(S_i\) 在固定的余下列上先对 \(u_i/(A+u_i)\) 和 \(v_i/(B+v_i)\) 作 Mellin 积分。两个上界的乘积产生降阶图的 \(s_{ab}^\nu\)。对 \(T_{ij}\) 则各有一对二维单纯形，积分出 \(s_{ab}^{2\nu}\)。令
\[
 d(\nu)=\int_{y+z<1}\frac{dy\,dz}{yz}
 \int_0^1\frac{dt}{t(1-t)}
 [yz\,t(1-t)]^\nu
 \big[\langle D_t\rangle_\psi-(1-t)O_0-tO_1\big].
\]
这里减去 t 的线性插值后，积分在原点有常规展开 \(d_0+\nu d_1+\cdots\)。记 \(G_1,L_2\) 为分别保留两胶子和单胶子的调节矩。无须取任何极点抵消条件，直接得到
\[
 \boxed{\displaystyle R= I+
 \frac{2(q_{01}-1)}{\nu^2}G_1+
 \frac{-Y_\nu q_{01}q_{11}+2Y_\nu^2-(q_{11}-2Y_\nu)^2+
 \nu^3 d(\nu)/2}{\nu^4}L_2+O(\nu).} \tag{2}
\]
具体地，对 \(B_u\) 先积分 \(r+s\) 得 \(1/(2\nu)\)。剩余有序项的 t 积分为 \(-\mathrm B(\nu,\nu)(O_0+O_1)/2\)，\(O_0\) 在 \(p=y/L,z\) 上的积分是 \(q_{01}q_{11}/\nu^2\)。\(B_v\) 相同。单纯形积分 \(\nu^2\int (rs)^{\nu-1}dr\,ds=Y_\nu\)，若再乘 \(P(r)-2\) 则得 \(q_{11}-2Y_\nu\)。三对 \(i,j\) 与 \(1/6\) 合为 \(1/2\)。

## 同端常数的解析求积

令 \(k=yz/(LM),\ h=1-k,\ p=y/L,\ c=xyz/L^2,\ e=L^2+(1-p)^2,\ \ell=\ln[L/(1-p)]\)。以
\[
 r=\frac{Mt}{L(1-t)},\quad T=\frac r{1+r},\quad
 \delta=\sqrt{1-4kT(1-T)}
\]
代换。方位平均通过 \(\langle 1/(a-b\cos\psi)\rangle=1/\sqrt{a^2-b^2}\) 及其导数完成。减去插值的核是
\[
 e[(1-T)/\delta-(1-t)]
   +c[(1-T)/\delta-(1-T)^2/\delta^3]
   +\{y\leftrightarrow z,\ t\leftrightarrow1-t\}.
\]
两个方括号对 \(dt/[t(1-t)]\) 的积分分别为 \(\ell,\ 1-k/h\)。再乘 \(\ln[t(1-t)]\) 的结果分别为
\[
 \begin{aligned}
 A_*&=\ell^2/2+2\operatorname{Li}_2(-y/x)+2\operatorname{Li}_2(z)
              -\operatorname{Li}_2(-yz/x),\\
 B_*&=(3-yz/x)\ln L-(1+yz/x)\ln M+
              2\left[\frac{L^2}{z+pL}-z\right]\ln x .
 \end{aligned}
\]
这些式子可用 \(r=w/[(1-w)(h+kw)]\) 推出。第一括号连同测度为 \(dw/w-dt/t\)，且
\[
 t=\frac{(L^2/x)w}{(1+yw/x)(1-zw)}.
\]
两项在下端须使用对应的切点，给出 \(\ell^2/2\)。第二括号连同测度有原函数
\[
 \frac{ -r-(3-4k)}{2h\sqrt{(1+r)^2-4kr}} .
\]
分部积分一次，剩下的有理函数用 \(w\) 作部分分式即可。

两种对称项分开时先乘 \((yz)^\eta\)，最后取 \(\eta\to0\)。对不含 \(\ln[t(1-t)]\) 的项，定义
\[
 \mathcal B(\eta)=\int\frac{dy\,dz}{yz}(yz)^\eta
       [e\,\ell+c(1-k/h)] .
\]
由于 \(dy\,dz/(yz)=dp\,dz/(pz)\)，被积方括号为
\[
 [(1-z)^2+(1-p)^2]\ln\frac{1-z}{1-p}
      +pz(1-p)-p^2z^2.
\]
所以只需 Beta 及其导数。设 \(B_j=\mathrm B(1+\eta+j,\eta),\ E_j=\mathrm B(1+j,\eta)\)，有
\[
 \begin{aligned}
 \mathcal B={}&\sum_{j=0,2} B_j E_{2-j}
 [\psi(1+\eta+j)-\psi(1+2\eta+j)-\psi(3-j)+\psi(3-j+\eta)]\\
 &+\frac{Y_\eta}{1+2\eta}
 \left[\frac1{(1+\eta)(2+\eta)}-\frac1{2(2+\eta)}\right].
 \end{aligned}
\]
其中 \(\psi\) 代表 digamma。展开后
\(\mathcal B(0)=-2+4\zeta_3,\quad
\mathcal B'(0)=163/16-6\zeta_3-2\pi^4/15\)。

余下的 \(e A_*\) 对 \(p\leftrightarrow z\) 对称化。权中的 \((1-z)^\eta\) 不能直接丢弃，其一次项乘到另一变量的极点。写 \(L=1-z\)，有
\[
\begin{aligned}
 \lim_{\eta\to0}\int\frac{dy\,dz}{yz}(yz)^\eta e A_*
  ={}&\int_0^1 \frac{dz}z(1+L^2)\ln L
       \left(\tfrac12\ln^2 L+2\operatorname{Li}_2(z)\right)\\
  &-2\int_0^1\frac{dz}z\ln L\int_0^1\frac{dp}p(1-p)^2\ln(1-p)\\
  &-\int_0^1\frac{dp}p\int_0^1\frac{dz}z
       [L^2+(1-p)^2]\operatorname{Li}_2(-pz/(1-p)).
\end{aligned}
\]
首行即上述极点补项。末行对 z 的三项原函数为 \(\operatorname{Li}_3\) 和 \(\operatorname{Li}_2\) 的零、一次矩，可用 \(\operatorname{Li}_3(-p/(1-p))\) 的标准反射关系回到 \(0,1\) 字母。对 \(cB_*\) 先积分 p，直接剩下
\[
 \int_0^1 dz\left[
 \frac{3-z}2\ln L
 +\frac{1-z^2+2z^2\ln z}{4L}
 +2(-L\ln L+L+\operatorname{Li}_2(z)-\zeta_2)
 -z\ln L+\frac z2\right].
\]
在[解析程序](../src/v20cmpure_exact.py)中调用[权四调和多对数矩](../src/v20edgeB2.py)后，常数为
\[
 \boxed{d_0=-4+8\zeta_3,\qquad
 d_1=\frac{105}8+\frac{5\pi^2}3-12\zeta_3-\frac{22\pi^4}{45}.}
\]
[解析分项](../results/v20cmpure_exact.json)和[独立角积分](../results/v20cmpure_tri_128.json)采用不同方法。[后者](../src/v20cmpure_tri.py)保留 \(y,z,T\) 三个变量并对方位直接平均，128 阶逐轴 Gauss 结果与两项闭式的最大绝对差为 \(2.4\cdot 10^{-12}\) 以内。

## 抵消和有限项

将式 (2) 加到[原方案式 (2)](v20pure.md)的反项。在两胶子切口上做同样的单胶子投影，还可得到
\[
 G_j=J+\frac{2(q_{j1}-1)}{\nu^2}L_{j+1}+O(\nu).
\]
在 \(u_i=0\) 时保留的夸克边带 \((1-v_i/(B+v_i))^{j\nu}\)，另一行取面同理。最高两个极点与两个矩的常数之差因而均已确定。剩余有限积分 \(J\) 只用 \(\nu=0\) 的核，与 j 无关。

[合并程序](../src/v20cmpure_lower.py)将前述关系和 \(L_j\) 对数一阶系数的线性关系代回，\(\nu^{-4},\ldots,\nu^{-1}\) 逐个恒等为零。[精确系数表](../results/v20cmpure_lower.json)的第 k 项为乘 \(G_j/\nu^2\) 或 \(L_j/\nu^4\) 的 \(\nu^k\) 系数，k 从 0 开始。由于所有零阶系数均为零，只需要 G 到一次项、L 到三次项。以[四体 n18 数据](../results/v20cmmix_four_18_32.json)和[三体数据](../results/v20cmmix.json)求值得到
\[
 6\int_0^1 z(1-z)H_5^{3g}(z)\,dz= I-157.66118817157\ldots .
\]
其中后一个数字的四体输入从 n14 到 n18 改变 \(1.48\cdot10^{-4}\)。原始数值合并的负幂最大余差是 \(1.28\cdot10^{-7}\)，没有拿来修正常数。

## 无切积分与误差的定义

[生产程序](../src/v20cmpure_conn.cpp)把第一行胶子按大小排成 \(1:r:r\ell\)，第二行排成 \(1:w:wd\) 后枚举六种排列。两行分别乘常数归一到 \(U=1-A,V=1-B\)。第一行排序另乘 6。测度变成四个比值、U 和 V 的六个对数微分，再乘两个归一的圆周微分。第一和第二方位分别用 \(\pi x^{3/2}/2,\ \pi y\) 变换，在每个采样点对两条胶子方位各加 0 或 \(\pi\) 后取四项平均。这里用了两条方位同时反射的不变性。

[分批计算](../src/v20cmpure_conn.py)选择三种参数化。每行的随机化都是独立 Sobol 扰动，种子从表中的首个数开始逐个增加。三者也使用互不重叠的种子。

|编号|比值坐标|U,V 坐标|首个种子|重复数|每次点数|
|---|---|---|---:|---:|---:|
|19|独立，幂 2.1|双三角，幂 2.5|11713|14|\(2^{19}\)|
|22|配对，幂 1.75|独立正弦平方|19313|12|\(2^{19}\)|
|23|配对，幂 1.7|双三角，幂 2.35|25973|10|\(2^{20}\)|

|独立扰动记录|式 (1) 的均值|均值标准误|
|---|---:|---:|
|[19](../results/v20cmpure_raw_19_2.1_2.5_19_11713.json)|−5.147462|0.025541|
|[22](../results/v20cmpure_raw_22_1.75_2.0_19_19313.json)|−5.105684|0.032883|
|[23](../results/v20cmpure_raw_23_1.7_2.35_20_25973.json)|−5.123870|0.006399|
|等权合并|−5.125672|0.014042|

独立比值取四个均匀数各自的 p 次幂。配对时分别对 \((r,w)\) 和 \((\ell,d)\) 操作，用 \(x^p\) 及 \(x^p[t(2-t)]^p,\ t=\min(2y,2-2y)\)，按 \(y>1/2\) 交换两者。双三角把 \(U\le V\) 的半个正方形按 \(U+V=1\) 切成两块。下块取 \(U+V=t^q,\ U/V=s^q\)，上块取 \(A+B=t^q,\ B/A=s^q\)。交换两行同时会把第二行排列变为逆排列，这里的半域因子 2 只在六张图完整求和时适用。

[汇总程序](../src/v20cmpure_report.py)等权平均这三种参数化的均值。若第 i 组独立扰动均值的样本标准差为 \(s_i\)，重复数为 \(m_i\)，给出的标准误为 \(\sqrt{\sum_i s_i^2/m_i}/3\)。三个均值的极差与四体输入的档位差单独报告。标准误反映扰动间的波动，对未抽到的稀有区域没有统一界。

[单点和端点检验](../tests/v20cmpure_test.py)用十条边直接重建 C，与矩阵正定表示交叉。原始树的闭式和子集递推交叉，投影中的四体混合螺旋度和五体树在单软面的结果交叉。测试还在 62 种单纯形坐标子集上共同缩放，检查局部余核趋零。另以长双精度检查新的样本及每个扰动中记录的最大贡献点。早期的原始四轴 Mellin 张量规则只用于验证最高极点，低阶格上常数项收敛缓慢，不参与生产均值。

[检验记录](../results/v20cmpure_verify.json)给出 50 组相点中直接十边测量与矩阵表示的最大缩放差 \(6.14\cdot10^{-16}\)，四体公式与五体单软面的最大缩放差 \(4.29\cdot10^{-16}\)。缩放因子为 \(1+|\text{参考值}|\)。将 62 组坐标分别乘 \(10^{-12}\) 和 \(10^{-24}\) 后，余核除以 \(1+|F_3|+|\sum S_i|+|\sum T_{ij}|\) 的最大绝对值从 \(1.26\cdot10^{-7}\) 降到 \(1.26\cdot10^{-13}\)。对每组独立选取 1024 个新样本，再加入各重复中的最大贡献点，双精度替换成长双精度造成的样本均值变化均小于 \(3.5\cdot10^{-10}\)。

从项目根目录执行以下命令需要已有的低粒子数矩文件。复用本次扰动归档时直接执行验证和汇总即可。若要重新计算全维积分，先执行带 --run 的汇总命令生成扰动，之后重新验证并做汇总。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20cmpure_exact.py
python src/v20cmpure_lower.py
python src/v20cmpure_tri.py 128
python src/v20cmpure_report.py --run
python tests/v20cmpure_test.py
python src/v20cmpure_report.py
~~~


