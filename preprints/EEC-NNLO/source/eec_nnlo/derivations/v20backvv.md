# 三体双虚项的背对背精确展开

取 \(y=1-z,\ v=\sqrt y,\ b=-\epsilon\)。沿用[原全角解](v20vv.md)的 \(a_s=\alpha_s(Q)/(2\pi)\)、Born 分母和开角 \(dz\) 密度。VV 已含三体的耦合反项，尚未加入四体实虚所需的耦合反项，也不含端点分布。色序为 FFF、FFA、FAA、FFf、FAf、Fff、S。

四体反项折叠区的辅助积分和四次单位根端值检验另见[奇次幂附录](v20backvv_odd.md)。该附录的有限阶核验与下面的三体全阶证明分别适用。

## 结果和两层最高对数

[有理系数表](../results/v20backvv.json.gz)存储 \(n=-1,\ldots,192\)。对任意 \(n\ge-1\) 的递推由下文给出。所有 Laurent 系数均有
\[
 [b^\lambda]VV_c
 =\sum_{n=-1}^\infty y^n\sum_{k=0}^{5+\lambda}(\ln y)^k
 \sum_{j=0}^5 v_{\lambda cnkj}Z_j,\qquad
 Z=(1,\zeta_2,\zeta_3,\zeta_2^2,\zeta_5,\zeta_2\zeta_3).
\]
\(v_{\lambda cnkj}\) 为有理数，\(-4\le\lambda\le0\)。没有半整数幂。这里对字和全角有理式先做投影，所以证明适用于任意 n。权五常数只出现在有限项，与 \(\ln y\) 无关。

[最高两层的多项式表](../results/v20backvv_high.json)更短。对于 \(k=\lambda+5\) 或 \(\lambda+4\) 和任意七色，
\[
 [b^\lambda\ln^k y]VV_c=
 \frac{P_{\lambda ck}(y)+Q_{\lambda ck}(y)\ln(1-y)}{y(1-y)^5}.
\]
这里左边表示将 \(\ln y\) 当独立符号取系数。两多项式次数均至多三。因
\[
 [y^i]\frac{1}{(1-y)^5}={i+4\choose4},\qquad
 [y^i]\frac{\ln(1-y)}{(1-y)^5}
 =-{i+4\choose4}(H_{i+4}-H_4),
\]
[单项函数](../src/v20backvv_high.py)只需提取 \(P,Q\) 乘以上述各项在 \(i=n+1\) 的卷积。负下标按零处理。以下是常数 Laurent 行 \(b^0\) 的例子。

|色|\(y^{-1}\ln^5 y\)|\(y^0\ln^5 y\)|\(y\ln^5 y\)|\(y^{-1}\ln^4 y\)|\(y^0\ln^4 y\)|\(y\ln^4 y\)|
|---|---:|---:|---:|---:|---:|---:|
|FFF|−1/12|581/60|1227/20|7/8|99/8|459/4|
|FFA|−4/3|−184/15|−981/20|221/72|−3149/72|−7235/24|
|FAA|−27/16|−207/16|−3649/80|85/288|−4591/288|−241/2|
|FFf|0|0|0|−7/18|8/9|15|
|FAf|0|0|0|−37/36|−287/36|−341/12|
|Fff|0|0|0|0|0|0|
|S|0|0|0|0|1/96|1/24|

## 一　两种尺度固定切向常数

三体投影仍取
\[
 s=\left(\frac{zt(1-t)}{1-zt},\,\frac{(1-z)t}{1-zt},\,1-t\right),
 \qquad T=\frac1{1+v},\qquad 0<t<T .
\]
[原有限 GPL 表](../results/v20vv_gpl.json.gz)将投影表示为各纯函数 \(\Phi_i(T)\) 和
\[
 K_{a,i}=\int_0^T\frac{\Phi_i(t)}{t-p_a}\,dt,\quad
 p=(0,1,1/z,1+i\sqrt{1/z-1},1-i\sqrt{1/z-1}).
\]
每个 \(\Phi\) 的 t 方程记作 \(d\Phi=\sum_{a=0}^4 A_a\Phi\,d\ln(t-p_a)\)。原投影已验证 qqg 中 \(d\ln(1+Z)\) 的额外边在物理行空间消失。本次使用同一行空间。所有矩阵严格降权，且 \(A_3=A_4\)。

先在 \(v\to0\) 时固定 t，再在 \(t\to0\) 取 \((\ln v)^0(\ln t)^0\) 常数。此时 \(s_1\sim v^2t,\ s_0\sim t,\ 1-s_2=t\)，各层缩放首项系数均为 1。所有裸对数的切向常数为零。算符的负实多对数用反演恒等式，负无穷常数在权一至四为 \(0,-\zeta_2,0,-7\zeta_4/4\)。三胶子纯函数沿用[正向边界](v20vseries.md)的 \(D_{01}=\zeta_2\)，其它 D 为零。

qqg 基为 \(G(h;Z)G(g;Y)\)，g 的字母编号 \(0,1,2,3\) 依次表示 \(0,1,1-Z,-Z\)。若 \(Y\ne s_2\)，交换[正向公式](v20vseries.md)中的 0、1 槽即可。若 \(Y=s_2\)，h 只保留空词。g 在两个端点同时有字母合并，按 \(g=abc\) 的所有顺序分割求和，先沿下端的 c，再沿体区的 b，最后沿上端的 a。记 \(e_r=d\xi/(\xi-r)\)，每个变换后的路径为 0 到 1。

* c 只允许 \(0,3\)。原路径坐标 q 改为 \(\xi=q/(q+Z)\)，得到 \(e_0-e_1,-e_1\)。
* b 取 \(0,3\mapsto0\)，\(1,2\mapsto1\)。
* a 非空要求 \(Z=s_0\)，且只含 \(1,2\)。此时 \(\xi=Z/(1-q)\)，得到 \(-e_0,e_1-e_0\)。上界 \(Z/(1-Y)\) 趋于 1，补量与 \(v^2\) 等价，故尺度对数没有常数部分。当 \(Z=s_1\) 时同一上界趋于 0，上区只留空词。

[实现](../src/v20backvv_anchor.py)对上述每个路径的正则化端值用 shuffle、对偶和权五以内 MZV 关系精确化简。体区的 t 微分只剩 \(A_0\,d\ln t+(\sum_{a>0}A_a)d\ln(1-t)\)。以这些初值建立 GPL 解并取 \(t=1\) 切向常数，得到体区的 \(\Phi_i\)。再加一个首字母 1，得到 \(K_{a,i}\ (a>0)\) 的体区切向常数。

折点附近令 \(\xi=v/(1-t)\)，上界变为 \(1+v\)。在固定 \(\xi\) 的首阶有
\[
\begin{aligned}
 d\ln(t-p_0)&\to 0,\qquad
 d\ln(t-p_{1,2})\to-d\ln\xi,\\
 d\ln(t-p_{3,4})&\to -d\ln\xi+
 \tfrac12d\ln(1+\xi^2)\ \pm i\, d\arctan\xi .
\end{aligned}
\]
这里 \(p_2-1\sim v^2\)，而实际路径始终有 \(1-t\ge v/(1+v)\)，所以不出现额外的 \(1-t\sim v^2\) 层。匹配区的 \(\ln(1-t)=\ln v-\ln\xi\)，切向常数可直接从体区传给 \(\xi=0\)。逐权积分到 \(\xi=1\) 时，\(\Phi\) 只有前两个实字母，\(K_3,K_4\) 还允许最外一层 \(d\arctan\xi\)。将这一区域的端值作为形式常数保留，后续只须知道纯 \(d\ln\xi\) 非空词在 1 为零。

这些初值与[移动极点的外层方程](v20vv_moments.md)配合。由于权严格下降，逐个前缀乘留数，余下的每个后缀代以其切向初值，就得到全角有理式乘固定字母词的有限展开。在此过程中把缩放区的非空词当独立常数，不作数值识别。七色组合完成后，它们的有理系数逐个严格消失。剩下的三体周期只有前述六元生成集合。

## 二　固定字母、奇偶性和递推

设 \(u=\sqrt{(1-v)/(1+v)}\)。原 u 方程的四条实字母写成 v 的形式为
\[
 \left(\frac{du}u,\frac{u\,du}{1-u^2},
      \frac{u\,du}{1+u^2},\frac{du}{1+u^2}\right)
 =\left(-\omega_2,\frac{-\omega_0-\omega_1+\omega_2}2,
 \frac{\omega_1-\omega_2}2,-\frac{\omega_3}2\right),
\]
\[
 \omega=\left(\frac{dv}v,\frac{v\,dv}{1-v^2},\frac{dv}{1-v^2},
                   \frac{dv}{\sqrt{1-v^2}}\right).
\]
用 \(J_{aw}'=\omega_a J_w/dv,\ J_\emptyset=1\)，纯零词 \(J_{0^k}=\ln^k v/k!\)，非空词的切向常数为零。原有理分母为 \(u^{10}(1-u^2)^8(1+u^2)^2\)。将分子的一项 \(u^m\) 连同分母改写后，得到
\[
 \frac{(1-v)^{\lceil m/2\rceil}(1+v)^{20-\lfloor m/2\rfloor}}
 {2^{10} v^8(1-v^2)^{5+(m\bmod 2)/2}}.
\]
[改写脚本](../src/v20backvv_words.py)由 [3511 条切向记录](../results/v20backvv_raw.json.gz)生成 [1274 个非零有理式](../results/v20backvv_words.json.gz)，含 170 个不同实词。检验每个分子中所有非零项 \(v^i\) 均满足
\[
 i+\#_2(w)+\#_3(w)\equiv0\pmod2 .
\]
总计 5126 项。等式的后两项决定 \(J_w\) 的幂次奇偶性，因此在约去有理分母后只剩 y 的整次幂。这里的对数作为独立符号处理。

对 \(v\partial_v\) 的四个卷积乘子为
\[
 K=\left(1,\frac{v^2}{1-v^2},\frac v{1-v^2},\frac v{\sqrt{1-v^2}}\right).
\]
设 \(r_{mk}=[v^m\ln^k v]K_a J_w\)。\(J_{aw}\) 对应系数为
\[
 f_{0,k+1}=r_{0k}/(k+1),\qquad
 f_{m,k}=\frac{r_{mk}-(k+1)f_{m,k+1}}m\quad(m>0).
\]
[递推程序](../src/v20backvv.py)取到 \(m=2(N+4)\)，以短词先行、对数次数降序推进。乘回有理权后，原先可能出现的 \(y^{-4},y^{-3},y^{-2}\) 三行逐词合计为零。最后用 \(\ln v=\tfrac12\ln y\)。

最高权 \(B=5+\lambda\) 由整个词表中的词长和常数权之和控制。在 \(J_w\) 中，显式对数次数至多等于尾零数。因此最高对数只来自 \(0^B\)，次高只来自 \(0^{B-1}\) 和 \(a0^{B-1}\) 的 \(a\ne0\) 分支。词表在后一种情形中只留 \(a=1\)，且上述三种权重均不带根号，均含 \(v^6\)。用 \(\int_0^v \omega_1=-\frac12\ln(1-y)\) 即得开头的闭式。两条路径在 \(n=-1,\ldots,192\) 的 13580 个色和对数槽均已核对。

## 三　收敛范围和测试

固定 \(\ln v\) 时，每个乘子的非零幂系数绝对值不超过 1。令 \(M_{w,k}\) 控制所有幂上第 k 个对数系数的绝对值，空词取 1。每次正阶卷积至多累加 m 项，因此可递推取
\[
 M_{aw,k}=\max\left(\mathbf1_{a=0,k>0}M_{w,k-1}/k,\
            M_{w,k}+(k+1)M_{aw,k+1}\right).
\]
在 \(0<y_*<R<1\) 上令 \(B_{\lambda c}\) 为对实词表相应行，逐词累加分子绝对值和、常数上界 \((1,2,2,3,2,3)\) 及 \(\sum_kM_{w,k}|\ln y_*/2|^k\) 三者之积。对 \(y^4 VV\) 在模 R 的圆上应用 Cauchy 估计，N 阶后的绝对尾界为
\[
 B_{\lambda c}\,
 \frac{(y_*/R)^{N+5}}
 {y_*^4(1-y_*/R)(1-\sqrt R)(1-R)^{11/2}}.
\]
这也给出整个开角的绝对收敛性。代码 enclose 用 Arb 包括求和舍入和此尾界。

[测试](../tests/v20backvv_test.py)在 \(z=0.5,0.75,0.93,0.9999\) 各取 \(N=32,96,192\)。七色五个 Laurent 幂共 420 个区间全部与[原 GPL 独立求值](../src/v20vv.py)相交。192 阶在四角上的最大绝对偏差小于 \(1.37\cdot10^{-47}\)，尾界最大 \(3.55\cdot10^{-37}\)。另将[前两极的初等函数式](../results/v20hardpole_exact.json)用 \(\operatorname{Li}_2(1-y)=\zeta_2-\ln y\ln(1-y)-\operatorname{Li}_2(y)\) 改写，清分母后比较全部 97776 个有理系数，均相等。[测试报告](../results/v20backvv_check.json)还提供 \(n=-1,0,1\) 的完整数据。

单个系数调用示例和全表复算命令如下。输入为正常光滑角度密度，两个端点的分布项另计。

~~~python
import v20backvv as vv
p = vv.coefficient(0, b_power=0, color='FFA')  # [log power, constant index]
q = vv.table(192)[0, 'FFF', 5, 0][1]            # 581/60
a = vv.enclose('0.75', nmax=96)
~~~

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20backvv_anchor.py
python src/v20backvv_words.py
python src/v20backvv.py 192
python src/v20backvv_high.py
python tests/v20backvv_test.py
~~~

