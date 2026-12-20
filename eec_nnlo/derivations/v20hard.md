# 已匹配三体项的全角解和加权积分

在 \(0<z<1\) 上，记 \(H_3(z)\) 为三体双虚修正与四、五体投影到三体的积分项之和，取 \(a=\alpha_s(Q)/(2\pi)\) 的三次系数，按 CDR 的 Born 率归一化，测度为 \(dz\)。[全角表](../results/v20hard_gpl.json.gz) 给出七列至多权五的 GPL 生成式。[求值器](../src/v20hard.py) 输出的列依次乘
\[
 C_F^3,\ C_F^2C_A,\ C_FC_A^2,\ C_F^2f,\ C_FC_Af,\ C_F f^2,\ \kappa,
\quad f=T_F n_f,\quad
\kappa=\frac{(N_c^2-1)(N_c^2-4)}{N_c^2}\frac{(\sum e_i)^2}{\sum e_i^2}.
\]
本项已含 Catani 有限余项和三体的两个矢量单态。与同一减除方案下留在四、五体的有限贡献合并时，三体只计 \(H_3\) 一次。单独的 [VV](v20vv.md)、已含天线积分减除的三体表和另一份三体单态都不能再加。此处未加入端点接触项。

## 局域相消

令 \(Y=s_{qg}/Q^2,\ Z=s_{\bar qg}/Q^2,\ W=s_{q\bar q}/Q^2\)，\(Y+Z+W=1\)，\(A=\log Y,\ B=\log Z,\ H=\log W\)。在 \(b=-\epsilon\) 的约定下，三体树及相空间中的公共因子是
\[
 T(b)=(1+b)(Y/Z+Z/Y)+2W/(YZ)+2b,\qquad
 M(b)=\frac{e^{-\gamma_E b}(YZW)^b}{\Gamma(1+b)}.
\]
[分项表](../results/v20virt.json) 剥去 \(C_F M(b)T(b)\)，以 \(b^4\) 预乘各项。记 [一圈干涉](v20vv.md) 减掉 \(qF_\epsilon\) 后、未乘 \(M\) 的系数为 \(D_{X,j}\)，\(X=F,A\) 对应一圈的 \(C_F,C_A\)。分项表中的变量满足
\[
 T(b)\sum_{j=0}^2 b^j h_{X,j}
 =\sum_{j=0}^2(-b)^jD_{X,j}+O(b^3).
\]
因此有限行所用 \(h_F,h_A\) 分别是两个有限干涉系数除以 \(T(0)\)。

[构造程序](../src/v20hard_build.py) 在有理多项式环中逐色验证
\[
 V_{\rm proj}=\mathrm{soft}+\mathrm{collinear}-\mathrm{overlap},\qquad
 V_{\rm proj}+R_{\rm proj}+V_{\rm virt}=b^4P,
\]
其中三个加数分别来自表中的 rv3、rr3、vv。六个非单态颜色的 \(b^0,\ldots,b^3\) 系数恒为零，即所有 \(b^{-4},\ldots,b^{-1}\) 极点相消。这里所有 \(h_{X,j}\) 都是独立变量。剩余的 \(P\) 不含 \(h_{X,1},h_{X,2}\)，且对 \(h_{F,0},h_{A,0}\) 至多一次。两个单态本来就从有限行开始。

第二次检验恢复每项的 \(T(b)M(b)\)，上式的 \(D_{X,j}\) 改由泡图和六维盒图逐阶计算。恢复的 vv 从 \(b^{-4}\) 到常数的五行均与 [未匹配 VV 的独立多项式](../src/v20vv_source.py) 完全相等。再加恢复后的 rv3、rr3，四个极点仍逐色恒为零，有限行等于
\[
 T(0)P\big|_{h_F=h_A=0}+
 D_{F,0}\partial_{h_F}P + D_{A,0}\partial_{h_A}P.
\]
这也解释了为何无需把一圈的高阶 \(\epsilon\) 系数带进匹配后的角积分。两次恒等检查针对给定的局域投影，不检验四、五体减除映射在整个相空间上的完备性。

## 角积分

取 \(d=1-zt\)，在三体相空间用
\[
 s=(zt(1-t)/d,\,(1-z)t/d,\,1-t),\qquad
 u=\frac{\sqrt z}{1+\sqrt{1-z}},\quad T_*=\frac{1+u^2}{2}.
\]
在 \(0<t<T_*\) 上对三种测量对和两半区求和，即对 \(s\) 的六个排列求和，公共权为 \(t^2(1-t)^2/(2d^3)\)。算符的纯函数是对数和 \(\mathrm{Li}_n\) 的乘积，\(n\le2\)。求导只产生 \(d\log s_j\) 和 \(d\log(1-s_j)\)，得到 109 个基函数、390 条非零微分边。对应的五个极点为
\[
 p=(0,1,1/z,1+i\sqrt{1/z-1},1-i\sqrt{1/z-1}).
\]
若 \(d\Phi=\sum_j A_j\Phi\,dt/(t-p_j)\)，令
\(K_i(w)=G(p_w;T_*)\Phi_i(T_*)-\sum_{j,k}(A_j)_{ik}K_k(jw)\)，其中 \(p_w\) 按词 \(w\) 依次取极点。高阶有理极点分部积分后，每块等于
\[
 P_*(T_*)\Phi(T_*)+Q_1K(1)+Q_2K(2)+2\,\Re(Q_3K(3)).
\]
各块均检查原点留数为零、共轭极点的系数互为共轭。积分下端的原函数常数取零。更多计算细节见 [GPL 递推及误差界](v20vv.md)。

表的 49 块中有 6 块为新算符，42 块为六种次序的 \(q\bar q g\) 余项和单态，另有一块为 \(ggg\)。后两组直接复用已有解析余项，非单态只取 \(20+11\)。表中没有保留未匹配 VV 的算符行。总计 13,332 条记录、5,660 个有理函数，需用 1,085 个不同的积分词。求值器复用原 GPL 递推和区间算法，并独立加载表及缓存。

### \(C_F f^2\) 的闭式

从 [F20 和 F11](../src/amplitude_antenna.py) 的两种次序提取对称干涉，除以 \(T(0)\) 后，有限余项及投影算符依次为
\[
 \frac{-11\pi^2-20(A+B)+6AB+9(A^2+B^2)}{54},
 \qquad
 \frac{1360-15\pi^2+60(A+B)-18AB-27(A^2+B^2)}{162}.
\]
所有对数在投影前就已消去。设 \(A_3(z)\) 为剥去 \(C_F\) 的树级三体角分布，则
\[
 H_{3,Fff}(z)=\left(\frac{680}{81}-\frac{8\pi^2}{27}\right) A_3(z),
\quad
 (1-z)A_3(z)=
 \frac{3(2z-3)(3z-2)}{2z^4}
 -\frac{(2z-3)(2z^2-6z+3)}{z^5}\log(1-z).
\]
这只描述已匹配三体在该色列上的贡献。

## 两个端点矩及 \(C\) 参数矩

按 [端点矩的有限部分约定](v20vv_moments.md)，定义
\[
 M_0=\mathrm{FP}_{\lambda=0}\int_0^1 z^\lambda(1-z)H_3(z)\,dz,\quad
 M_1=\mathrm{FP}_{\lambda=0}\int_0^1 z(1-z)^\lambda H_3(z)\,dz,\quad
 C_{\rm par}=6\int_0^1z(1-z)H_3(z)\,dz.
\]
[两端级数法](../src/v20hard_moment.py) 在 \(u=1/2\) 取边界，用 236 阶幂对数级数和 74 位工作精度求得 [三个矩的区间及分解](../results/v20hard_moments.json)。\(C_{\rm par}\) 的七列为

|色列|FFF|FFA|FAA|FFf|FAf|Fff|S|
|---|---:|---:|---:|---:|---:|---:|---:|
|三体部分|154.72852884|−369.80654690|160.43585310|114.73494995|−89.31411066|35.44170268|−0.19611400|

[另一条积分路径](../src/v20hard_c.py) 先在单个事件上完成测量加权。令 \(x_i=2E_i/Q,\ z_{ij}=s_{ij}/(Q^2x_i x_j)\)，则
\[
 \sum_{i<j}\frac{x_i x_j}{2}z_{ij}(1-z_{ij})
 =\frac{YZW}{(1-Y)(1-Z)(1-W)}.
\]
它直接在 Dalitz 三角形上积分。采用一圈天线的 \(D_{X,0}\) 表达式，取 \(G_h=G(h;Z),\ G_g=G(g;Y)\)，后者的字母 \(2,3\) 分别代表 \(1-Z,-Z\)。用
\[
 \log W=G_{(1)}(Z)+G_{(2)}(Y),\quad
 \mathrm{Li}_2(1-Y)=\zeta_2-G_{(1,0)}(Y),\quad
 \mathrm{Li}_2(1-W)=-G_{(0,1)}(Z)-G_{(1)}(Z)G_{(3)}(Y)-G_{(3,2)}(Y)
\]
及 \(Y,Z\) 的相应关系，将所有乘积用 shuffle 展开。沿用 [Dalitz 约化](amplitude_qqg_moments.md)，先对 \(Y\) 从零积到 \(1-Z\)，再对 \(1-Z\) 积分。仅在这条核验路径上，从旧天线 \(20+11+R\) 的矩中精确减去重新积分的 \(R\)，得到 \(20+11\)。两单态取旧的独立 Dalitz 解析矩。[七列精确式](../results/v20hard_c.json) 除 \(\pi,\zeta\) 外使用 208 个至多权六的 \(G(a_1,\ldots,a_k;1)\)，\(a_j=0,1,2\)，已用 \(G(2,1;1)=\pi^2/12\) 化简。

对 \(Fff\) 另用树级闭式积分。将 \((1-z)A_3(z)\) 展开成 \(z^{n-1}\) 乘常数或 \(\log(1-z)\)。\(M_0\) 中后者的 Mellin 积分为 \(-(\psi(n+1+\lambda)+\gamma_E)/(n+\lambda)\)。\(M_1\) 用 \(\mathrm B(n+1+\eta,\lambda)\) 及其对 \(\lambda\) 的导数，先取辅助变量 \(\eta\) 的常数项，再取 \(\lambda\) 的有限部分。结果是
\[
 (M_0,M_1,C_{\rm par})_{Fff}=
 \left(\frac{680}{81}-\frac{8\pi^2}{27}\right)
 \left(\frac{23}{48},\frac{11}{4}+\frac{\pi^2}{6},4\pi^2-33\right).
\]

## 数值检查和复算

[九角检验](../results/v20hard.json) 使用 \(z=0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.95,0.99\)。直接求积在未折叠的区间分别取 \(q\bar q\) 和两倍 \(qg\)，采用 [一圈天线](../src/ibp_vv.py) 代替原六维盒图。新算符与双指数求积的最大绝对差为 \(2.48\times10^{-26}\) 以内。非单态余项与旧长双精度微分方程的最大差为 \(9.20\times10^{-14}\) 以内，\(q\bar qg\) 单态与独立输运、\(ggg\) 与 104 点求积的对应差分别为 \(1.08\times10^{-15}\)、\(1.16\times10^{-25}\) 以内。九角求值的最大球半径低于 \(2.84\times10^{-24}\)。

[矩核对](../results/v20hard_moment_checks.json) 中，两条路径的 \(C_{\rm par}\) 中点和约 40 位十进制值的最大差为 \(4.51\times10^{-38}\) 以内。端点级数给出的最大球半径为 \(1.42\times10^{-26}\) 以内。中点之差只用于核对，不能代替误差界。端点展开在 \(z=64/289,\ 16/25,\ 576/625\) 与直接全角求值的区间逐色重叠。所有这些核对都以相同的局域投影方案为前提。

在项目目录设置 Python 路径，第一条 Python 命令直接读取全角表，后续命令用于重建与核对。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20hard.py 0.5 --digits 18
python src/v20hard_build.py
python tests/v20hard_test.py --full --save
python src/v20hard_moment.py
python src/v20hard_c.py
python tests/v20hard_moment_checks.py
~~~

在 Python 中调用 v20hard.evaluate('0.5', digits=18) 返回七个 mp.mpf。需要区间时调用 v20hard.enclose('0.5', digits=18)。角度参数按 str(z) 解读，靠近端点时可传入十进制字符串。
