# 一圈三重共线的裸 RV 正向系数

**FFf 的 17 族现有[逐阶解析解](v20rvjet_exact.md)和[精确常数表](../results/v20rvjet_exact_FFf.json)。** 下文保留独立的有限 b 数值途径，便于交叉核验。精确表里的 FFf 已含下列 FFf 数值小计和旧的顶角贡献。

这份计算从四体迹出发，抽取 \(z^{-1+3b}\) 的系数 \(A_{3,\mathrm{RV}}\)，其中 \(b=-\epsilon,\ h=1+b\)。采用 Born 归一化和 \(\alpha_s/(2\pi)\) 展开。换成喷注函数所用的 \(\alpha_s/(4\pi)\) 约定时，\(K_{3q;3}=16A_{3,\mathrm{RV}}\)。这项只覆盖一次虚圈加三体共线的切割。构造三圈接触还需要四体实辐射、两体虚修正等切割及重整化。

[最终汇总](../results/v20rvjet_eik.json) 的 partial_total 用 b 展开。K3q3_epsilon 则已经乘 16 并换成 \(\epsilon\) 展开。两者的数组均按幂次 −6 到 1 排列。FFf、Fff 两色覆盖全部输入族，其余颜色只作小计。积分采用下文的解析递推，Laurent 系数以复圆离散傅里叶投影确定。误差指标为两套独立半径和截断阶数所得差值，未给出严格误差界。

表中给出 \(K_{3q;3}\) 的数值。最后一行只列新增部分，便于和已完成的次级流计算衔接。完整 FFf 已含最后一行。

|颜色或子项|\(\epsilon^{-3}\)|\(\epsilon^{-2}\)|\(\epsilon^{-1}\)|\(\epsilon^0\)|\(\epsilon^1\)|
|---|---:|---:|---:|---:|---:|
|FFf|6.1333333333|103.935555556|947.97008278|6511.24952462|39858.2265299|
|Fff|0|4.08888888889|66.3792592593|600.301001421|4185.85169849|
|FFf 减 PS_virtual 与 SS_virtual|约 0|5.388888889|56.95783991|263.31685688|602.85211454|

FFf 中最后两个积分族分别用 12 点、半径 0.024、递推 114 阶和 16 点、半径 0.016、递推 150 阶计算。换成 K 后，上表五阶的两次差值依次为 \(2.4\times10^{-10},1.2\times10^{-9},6.0\times10^{-9},3.0\times10^{-8},1.5\times10^{-7}\)。前三个更高极点在精细复圆上绝对值均小于 \(2\times10^{-17}\)。新增部分的双极点数值与 \(97/18\) 相符，这个有理数仅为辨识结果。

## 1. 从原始迹抽取正向区域

把一条硬反冲腿记为 3，另外三腿记为 0、1、2。定义
\[
 x=s_{03},\quad y=s_{13},\quad r=s_{23},\quad x+y+r=1,\qquad
 (s_{01},s_{02},s_{12})=z(p,q,f).
\]
在固定内对 01 角度的坐标里，\(p=xy,\ q=xrD,\ f=yrE\)，
\(D=|U|^2,\ E=|U-e|^2,\ e^2=1,\ F=p+q+f\)。

原始一圈分母由递增的位掩码链 \(N_i\) 标记，第一项为 0。用硬腿的比特将其分为两段。保留的一段 I 至少含有一条非零的内部不变量。若 I 在链尾，令 \(\ell=-\ell'-P_{\rm last}\)，反向重排掩码和整个分子。采用 Cheng–Wu 规范 \(\sum_{i\in I}\alpha_i=1\)，另一段 J 置 \(\alpha_j=z\tau_j\)，得到
\[
 {\cal F}_{\rm loop}=z\Big({\cal F}_I+\sum_{j\in J}\tau_j\Lambda_j\Big)+O(z^2),
\quad {\cal F}_I=\sum_{i<l\in I}\alpha_i\alpha_l\,s_{N_i\triangle N_l}/z,
\quad
 \Lambda_j=\sum_{i\in I}\alpha_i\sum_{k\in (N_i\triangle N_j)\setminus\{3\}}x_k .
\]
其中 \(x_0=x,x_1=y,x_2=r\)。硬腿出现前后的任意两点之间，只要还差一条软腿，硬交叉项就严格为正。若大参数同时跨越两段且硬二次型为零，则只能在相邻两掩码刚好相差硬腿的那条边上。该边上没有内部不变量。在其邻域，每一条软二次型的离边小参数也出现在一个无 z 抑制的硬交叉项中。因此那里不产生独立的圈积分 \(z^b\) 支。全软段内的端点由维数延拓处理。

记 \(V_i=2\ell\cdot p_i,\ U_0=\ell^2\)。\(U_0,V_0,V_1,V_2\) 缩放一阶，\(V_3\) 与硬边为零阶。对于外分母列表 E，由维数齐次性，保留分子中
\[
 H=\deg(s_{03},s_{13},s_{23},V_3)=1+|J|+\#\{m\in E:3\in m\}
\]
的单项。反向移动环动量后未发现更高 H 项。这一步必须先变换整个多项式再筛选。

[原始投影](../src/v20rvjet_region.py) 把 1667 个非无标度输入行归并为 [624 个颜色与分母族](../results/v20rvjet_region.jsonl.gz)，保留 167643 项有理系数。依次为 FFF 134、FFA 209、FAA 209、FFf 17、FAf 52、Fff 3，单态没有剩余行。随后作张量高斯平均。将 \(L_k=\sum_{i\in I,\ k\in N_i}\alpha_i\) 和 \(L_3=\sum_{j\in J}\tau_j\) 代入 \(U_0\mapsto\sum s_{kl}L_kL_l,\ V_i\mapsto-\sum_{k\ne i}s_{ik}L_k\)，这里内部边取 p、q、f。第 m 次拉普拉斯收缩后，若余下单项为 \(\alpha_I^\nu\tau_J^\eta\)，积掉全部 \(\tau\) 得
\[
 A_0=|I|-2-m-|\eta|,\quad a=A_0-b,\quad
 \Gamma(a){\cal F}_I^{-a}\alpha_I^\nu\prod_{j\in J}\frac{\eta_j!}{\Lambda_j^{1+\eta_j}}.
\]
[标量化代码](../src/v20rvjet_scalar.py) 生成 [53998 项标量数据](../results/v20rvjet_scalar.jsonl.gz)。每行记录颜色、N、七元指标及 \(d_{\rm CDR}=4+2b\) 的系数多项式。七元指标为 \((\mathbf p,k,\mathbf X,\mathbf Z,A_0,\nu,\eta)\)，分子外的因子为
\[
 p^{p_0}q^{p_1}f^{p_2}F^{-k}
 \prod_{i=0}^2 x_i^{X_i}(1-x_i)^{-Z_i}.
\]
阶乘已计入系数。逐项有 \(\sum p_i-k-A_0=-2,\ \sum X_i-\sum Z_i-|\eta|-|J|=1\)。

## 2. 三个测量对的公共积分

对内对 01 定标后，其余两对通过整体横向缩放即可加入。若 Y 表示上节的迹、参数积分与外因子之和，则
\[
 A_{3,\rm RV}=\frac{e^{-3\gamma_E b}\cos(\pi b)}{2h\Gamma(h)}
 \int_\Delta dx\,dy\,(xyr)^{2h-1}
 \int\frac{d^{2h}U}{\pi^h}
 \left[xy+xrD^{-3b}+yrE^{-3b}\right]Y .
\]
权中的 \(D^{-3b},E^{-3b}\) 来自 \(\int dz'\,(z')^{-1+3b}\delta(z-z'D)\) 及 E 的对应式。原始迹本身已经遍历硬腿与粒子标签，不能再补对称因子。对 1+3 分母可分的原始 304 行，另由[全角解的第二个 Gauss 连接分支](v20rv_wide.md)直接读取零次项。程序 [v20rvjet.py](../src/v20rvjet.py) 采用这一独立路径，输出 [split](../results/v20rvjet_split.json)。该表包含全部外掩码和圈掩码都不含硬腿的正向贡献。

[单内边程序](../src/v20rvjet_line.py) 处理 \(N=(0,3),(0,1,3),(0,7),(0,7,15)\) 且外掩码属于 \(\{3,7,9,10,11,12\}\) 的族。最后一类有 \(\Lambda=\alpha_0\)。这些圈参数积分直接给出 Gamma 商。交换 0、1 后，消去 E 的非负整数次幂，所需横向积分为
\[
 \int\frac{d^{2h}U}{\pi^h D^m F^k}=
 \frac{\Gamma(h-m)\Gamma(m+k-h)}{\Gamma(h)\Gamma(k)}
 [r(1-r)]^{-k} C^{h-m-k}
 {}_2F_1(h-m,m+k-h;h;t),
\quad C=\frac{y(1-y)}{r(1-r)},\quad t=\frac{yr}{(1-r)(1-y)}.
\]
对剩余 \(x^{X-1}y^{Y-1}r^{R-1}(1-y)^V(1-r)^W\)，换元 \(a=y/(1-r),\,d=r/(1-y),\,t=ad\)，积掉一个变量。除了上式的 Gauss 函数，留下的权为
\[
 B(P,Q)t^{R-1}(1-t)^{X-1}\,{}_2F_1(X+R+W,P;P+Q;1-t),
 \qquad P=X+R+V,\quad Q=X+Y+W.
\]
两维系统取张量积，再在两个半区间做矩递推。

## 3. 双质量三角与交叉内边

[第二套坐标](../src/v20rvjet_rotate.py) 令 \(w=x/(1-r)\)，并设
\[
 U=(1-w)e+\sqrt{\frac{w(1-w)(1-\rho)}{r\rho}}\,n,\quad
 P=p/F=(1-r)\rho,\qquad v=\frac{r\rho}{1-P},\quad \rho=P+(1-P)v .
\]
这里 n 是单位向量，\(F=(1-r)w(1-w)/\rho\)。定义
\[
 T=v(1-w)+(1-v)w+2\sqrt{vw(1-v)(1-w)}\,e\cdot n.
\]
则 \(q/F=(1-P)T,\ f/F=(1-P)(1-T),\ D=(1-w)T/v,\ E=w(1-T)/v\)。抽出齐次因子后，相空间变为
\[
 (xyr)^{2h-1}dx\,dy\frac{d^{2h}U}{\pi^h}F^{-2+b}
 =\frac{P^{1+5b}(1-P)^{1+2b}}{\Gamma(h)\rho^{2+8b}}
 [w(1-w)]^{4b}[v(1-v)]^b\,dP\,dw\,dv\,d\Omega_{\rm norm}.
\]
对 \(N=(0,3,7)\)，或将 \(N=(0,1,7)\) 连同软腿次序反向，圈积分除去 \(F^{-a}\) 后为
\[
 \Gamma(a)B(1+\nu_0-a,2+\nu_1+\nu_2-a)B(1+\nu_1,1+\nu_2)
 {}_2F_1(a,1+\nu_1;2+\nu_1+\nu_2;1-P).
\]
对 \(N=(0,3,11)\) 则为带 \(\Lambda=\alpha_0(1-r)\) 的单内边圈。两类都能在 \(t=1-P,\ u=1-v\) 坐标中计算。

角平均采用
\[
 Y_A(v)=\int_0^1dw\,[w(1-w)]^{h-1}w^A\langle T^B(1-T)^C\rangle_n .
\]
若 \(C=0\)，它等于 \(B(h+A,h+B)\,{}_2F_1(-A,-B;h;1-v)\)。交叉分母还需要一般 C。记 \(L=h+B+A-1,\ K=2h+B+C+A-1\)，则 [三分量系统](../src/v20rvjet_spin.py) 为
\[
 v(1-v)\frac{d}{dv}
 \begin{pmatrix}Y_A\\ vY_A'\\Y_{A-1}\end{pmatrix}
 =
 \begin{pmatrix}
 0&1-v&0\\
 -A(2h+A-1)v&1-v-h(1-2v)&A(h+A-1)v\\
 -K(1-2v)&2K(1-v)/A&L-(2h+B+C+2A-2)v
 \end{pmatrix}
 \begin{pmatrix}Y_A\\ vY_A'\\Y_{A-1}\end{pmatrix}.
\]
第二行来自球面拉普拉斯算符作用在 \(w^A\) 上。第三行先用 \(2v(1-v)\partial_v w=v-T+(1-2v)w\) 消去含一个 T 的额外矩，再对球面梯度 \(\nabla T\) 分部积分。零端正则初值为 \((B(L+1,h+C),0,B(L,h+C))\)。碰撞支 \(v^L\) 的首项只在第三分量，系数由局部 \(w,T\to0\) 给出，此处 \((1-T)^C\to1\)。与 C 为零的 Gauss 连接比较即得
\[
 \frac{\Gamma(h)\Gamma(h+A-1)\Gamma(h+B)\Gamma(-L)}
 {\Gamma(1-A)\Gamma(-B)\Gamma(h+L)} .
\]
以 \(Z(t)=\int_0^1u^{h-1}(1-u)^{M-1}(1-tu)^{-d}G(u)\,du\) 表示余下角积分。若 \(G'=(R_0/u+R_1/(u-1))G\)，则展开系数满足
\[
 (n+1)(n+h+M+R_0+R_1)Z_{n+1}=(n+d)(n+h+R_0)Z_n .
\]
因此只需将矩阵维数翻倍。\(Z_0\) 由 Gauss 求和或半区间矩确定。对 FFf 的交叉泡图，外补因子为 \(1-y\) 时改用 02 作为参考内边。两份外补因子同时存在时，没有 F 分母，横向积分直接退化成无质量泡图。实现见 [mixed](../src/v20rvjet_mixed.py)。

## 4. 两个带非平凡 eikonal 分母的 FFf 族

剩余两族均为 \(N=(0,3,7,15)\)，外掩码分别为 \((3,3,7)\) 和 \((3,3,11)\)。在这两族中 \(\nu_0=\eta=0\)。置 \(\alpha_0=\xi,\ \alpha_1=(1-\xi)\lambda,\ \alpha_2=(1-\xi)(1-\lambda)\)。此时
\[
 {\cal F}_I=F\xi(1-\xi)(1-t\lambda),\qquad
 \Lambda=\xi+r(1-\xi)\lambda,\qquad
 r=t(1-u)/(1-tu).
\]
定义 \(l=1+\nu_1,\ m=1+\nu_2,\ s=l+m-a\)。积掉 \(\xi\)，除去 \(F^{-a}\Gamma(a)B(1-a,s)\) 后，新积分是
\[
 J(t,r)=\int_0^1d\lambda\,
 \lambda^{l-1}(1-\lambda)^{m-1}(1-t\lambda)^{-a}
 H(r\lambda),\qquad H(z)={}_2F_1(1,s;1-a+s;1-z).
\]
在 \(Z(t)\) 的积分号内乘入 J，并令 \(d=6+8b\)。[双重递推](../src/v20rvjet_eik.py) 用如下方法避免两层数值求积。

列向量 \((H,1)^T\) 在 \(z=0,1\) 的留数为
\[
 C=\begin{pmatrix}-a&a-s\\0&0\end{pmatrix},
 \qquad D=\begin{pmatrix}a-s&s-a\\0&0\end{pmatrix}.
\]
把积分的 \(\lambda,1-\lambda\) 幂各提高 1，记新的向量被积函数为 g。根为 \(q_i=0,1,1/t,1/r\)，留数为 \(R_i=lI+C,mI,-aI,D\)。对 \(Y_i=\int g\,d\lambda/(\lambda-q_i)\)，分部积分给出
\[
 \sum_iR_iY_i=0,\quad
 dY_i=[-aI\,d\log t+(C+D)d\log r]Y_i+
 \sum_{j\ne i}R_j(Y_i-Y_j)d\log(q_i-q_j).
\]
由第一式消去 \(Y_1\)，\(Y_3\) 只需保留两个分量之差，得五维系统。J 为 \(Y_0-Y_1\) 的第一分量。所有根差只产生 \(t,1-t,u,1-u,1-tu\) 五个字母。与角系统取张量积后，对 u 的三个根 \(0,1,1/t\) 再用同一公式。从而 01 测量只需要十维系统，02、12 合并后需要二十维系统。

当 \(t\to0\) 时，H 的两个首项为
\[
 -(s-a)/a,\qquad (s-a)B(s-a,a)z^{-a}.
\]
因而初值逐支由 Beta 函数和一项 Gauss 求和得到。先求至 \(t=1/2\)，用半区间递推计算余下的带权积分。部分中间矩阵有表观共振，代码将 M 与外端幂次分别移动 \(2^{-\lfloor N/2\rfloor}\) 的 1、3、7 倍，同时增大 N 检查消去。该调节只用于数值计算中间基。两种维数的系统都用另一条路径交叉检查，将 H 在 z 为零处分支展开，逐项作 Gauss 积分和四维卷积。

## 5. 归并和复算

|颜色|split|line 新增|rotate 新增|mixed 新增|eik 新增|尚未积分|
|---|---:|---:|---:|---:|---:|---:|
|FFF|22|0|0|0|0|112|
|FFA|32|5|2|0|0|170|
|FAA|32|12|6|0|0|159|
|FFf|5|5|2|3|2|0|
|FAf|12|14|4|0|0|22|
|Fff|1|2|0|0|0|0|

每行单位是小角投影后归并的颜色与分母族。各表中的 isolated 是交叉核对用的重叠部分。依次取 [split.total](../results/v20rvjet_split.json)、[line.connected](../results/v20rvjet_line.json)、[rotate.connected](../results/v20rvjet_rotate.json)、[mixed.connected](../results/v20rvjet_mixed.json) 和 [eik.total](../results/v20rvjet_eik.json) 各一次。FFf 和 Fff 还可将前三个 isolated 相加，与 split.total 独立核对。已有 [Barnes 结果](../results/v20end_barnes.json) 的 Fff.K 和 FFf 的 PS_virtual 加 SS_virtual 分别等于此处完整 Fff、以及 \(N=(0,1,3)\) 的 FFf 小计，不能重复加入。

在项目根目录设置 PYTHONPATH 为 build/lib 与 src 后，依次运行下面的脚本。已有的复圆点会复用，未生成的点才重新计算。两个原始张量文件只在重新生成投影时需要写回。

~~~powershell
python src/v20rvjet_region.py
python src/v20rvjet_scalar.py
python src/v20rvjet.py 2
python src/v20rvjet_lrun.py 2
python src/v20rvjet_rrun.py 2
python src/v20rvjet_mrun.py 2
python src/v20rvjet_erun.py 2
python tests/v20rvjet_test.py
~~~
