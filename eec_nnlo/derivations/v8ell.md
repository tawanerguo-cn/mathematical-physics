# 带对数的横向积分与原始五体迹的独立核验

沿用[能量约定](v7energy.md)，Born 归一、CDR、\(a_s=\alpha_s/(2\pi)\)、开放区间每个无序对 \(x_ix_j/2\)。下文的 \(h\) 专指 \(H_0=(1-z)/(1-T)\)，与前文表示半横向维数的 h 不同。全篇固定 \(T,r_i,q_i\)，用 \(z=3/5\) 时的第七轮有理相点。结果均未乘外部体积、Born 自旋与耦合系数。

## 1. 在带对数的积分上消去第三个平方根

记 \(r=r_3,q=q_3,P=D_1D_2,m=1+h(rq-Tt),D=m^2-4hrq,F=PD\)。设四个实单根 \(a<b<c<d\) 使 \(P=(t-a)(t-b)(c-t)(d-t)\)。物理区为 \([b,c]\)。四腿质量分母
\[
g(w,t)=-rw^2+mw-hq,\qquad w=h+(1-h)v
\]
在物理区为正。写 \(w_\pm=(m\mp\sqrt D)/(2r)\)，\(v_\pm=(w_\pm-h)/(1-h)\)。于是
\[
\ell=\log\left|\frac{(1-v_+)v_-}{(1-v_-)v_+}\right|,\qquad
\boxed{\frac{\ell}{\sqrt D}=\int_h^1\frac{dw}{g(w,t)}}.
\]
在固定 \(w\) 上，\(g(w,t)\) 对 \(t\) 至多一次。因此全部有理 \(R\) 的
\[
 J[R]=\mathrm{F.p.}\!\int_b^c R(t)\ell(t)\frac{dt}{\sqrt F}
\]
可先按 \(t\) 化为**同一椭圆曲线**上的有理微分。本节也给出没有剩余求积的收敛级数。上式说明单个六次根式的几何单性不排斥按别的次序利用椭圆积分，未证明最后的积分属于普通椭圆多对数。

### 可认证的任意有理分子和分母

令 \(t=\mu+\Delta x,\mu=(b+c)/2,\Delta=(c-b)/2\)。除去 \(dx/\sqrt{1-x^2}\) 的核为
\[
 f(x)=\frac{\ell}{\sqrt{D(t-a)(d-t)}}.
\]
定义 \(p_0=(1-q)(1-rh)/(hT),p_1=(1-r)(1-qh)/(hT)\)，使 \(g(h,t)=h^2T(p_0-t),g(1,t)=hT(p_1-t)\)。取
\[
 1<\rho<\min(\mu-a,d-\mu,p_0-\mu,p_1-\mu)/\Delta.
\]
圆盘 \(|x|\le \rho\) 中 \(\Re g\) 作为 \(w\) 的凹函数在端点之一取最小值，故置 \(l=\mu-\rho\Delta,u=\mu+\rho\Delta\) 后有
\[
 |f(x)|\le M=\frac{1-h}{\min(g(h,u),g(1,u))\sqrt{(l-a)(d-u)}} .
\]
用实球幂级数生成 \(f\) 的前 \(N\) 项，再按二项式转为 \(\sum_{n<N}c_n T_n(x)\)。对多项式部分直接用反正弦矩。对于极点 \(s\)，取 \(p=(s-\mu)/\Delta,\sigma^2=p^2-1,\sigma\sim p\) 于无穷远。由 \(x=\cos\theta\) 的单位圆积分，
\[
 \int_{-1}^1\frac{T_n(x)\,dx}{(t-s)\sqrt{1-x^2}}
 =-\frac{\pi (p+\sigma)^{-n}}{\Delta\sigma}.
\]
取 \(s\) 的 \(j-1\) 次 Taylor 系数即可求 \(j\) 重极点。对区间内部的实极点，取上下绕行平均，即简单极点的主值或高阶的 Hadamard 有限部分。这里只有当各项使用同一条路径并把抵消项一起还原时，才能认作物理贡献。

余项 \(E_N=f-\sum_{n<N}c_n T_n\) 满足
\[
 \|E_N^{(j)}/j!\|_\infty\le M\rho^{-N}\sum_{i=0}^j \binom{N}{j-i}
 \frac{\rho}{(\rho-1)^{i+1}}=:B_j .
\]
由 Cauchy 系数界和二项卷积即得。区间外 \(j\) 重极点乘余项时上界为 \(\pi B_0/\mathrm{dist}(s,[b,c])^j\)。对区间内极点，先减去 \(E_N\) 在极点处的 \(j-1\) 次 Taylor 多项式，其每一项除以极点后，反正弦权有限部分均为零。剩余项上界为 \(\pi B_j/\Delta^j\)。各自乘部分分式系数的绝对值再加总，另计多项式部分。端点极点、退化根或无上述圆盘时程序拒绝套用。

[级数程序](../src/v8ell.py)读取[六色有理系数](../results/v8trace.json)，对每色 6 个内部伪极点用同一有限部分约定，210 项并用 512 位球算术。独立求积取 \(t=\mu+\Delta\cos(\theta+i\eta\sin\theta)\) 并取实部，\(\eta\le1/4\) 且小于所有外部极点对应的椭圆参数对数。样本中该变形不绕过其他分支，直接按两根的对数相减。[结果](../results/v8ell.json)还包括人为的内外重极点例子。下表仅指固定四腿质量的 \(J[R]\)，**未乘** \(1/(2L)\)，尚有别的对数与有理部分。

|色|单项有限部分|
|---|---:|
|FFF|644811.047518974|
|FFA|−2633799.15427385|
|FAA|−21027350.9187707|
|FFf|25338105.2443396|
|FAf|16397032.4430683|
|S|−58265.9254440770|

## 2. 从零边界直接输运带对数的五个周期

记 \(J_j=J[t^j]\)，\(0\le j\le4\)。在 \(\mathbb Q(h)[t]\) 中取
\[
 B_j=(t^jF_h/F_t)\bmod F,\quad
 R_j=\frac{B_jF_t-t^j F_h}{2F}-B_j',\quad
 \mathcal V_j=t^j\partial_h-B_j\partial_t.
\]
因 \(F_h=P D_h\)，故 \(P\mid B_j\)，物理端点的全导数没有边界项。还得到 \(D\mid \mathcal V_jD\)。令 \(A_0=m-2rh,A_1=2r-m\)，可写
\[
 \ell=\sum_{\nu=0,1}\log\left(\frac{\sqrt D+A_\nu}{\sqrt D-A_\nu}\right).
\]
将 \(d_t(B_j/\sqrt F)\) 对 \(\ell\) 分部积分，连同 \(\partial_h\ell\) 恰好得到
\[
 \frac{dJ_j}{dh}=J[R_j]+\int_b^c\frac{dt}{\sqrt P}
 \sum_{\nu=0,1}
 \frac{A_\nu(\mathcal V_jD)/D-2\mathcal V_j A_\nu}{A_\nu^2-D}.
\]
这里 \(\deg R_j\le4\)。源项中 D 的分母完全消去，\(A_\nu^2-D\) 与 \(t-p_\nu\) 成正比。故只需要 \(K_j=\int_b^c t^jdt/\sqrt P\) 的前三个和 \(U(p_\nu)=\int_b^c dt/[(t-p_\nu)\sqrt P]\)。更高多项式用 \(d(t^k\sqrt P)\) 递降。置 \(P=t^4+P_3 t^3+\cdots\)，对 \(d(\sqrt P/(t-p))\) 作同样处理，
\[
 P(p)\frac{dU}{dp}=-\tfrac12 P'(p)U+
 K_2+\tfrac{P_3}{2}K_1-p(p+P_3/2)K_0 .
\]
这将五个对数周期、三个常量和两个移动第三类积分合成一个十维有理连接。此为上界，未断言十个函数独立。

在 \(h=1\) 即 \(z=T\) 处 \(J_j=0\)，\(p_0=p_1=(1-q)(1-r)/T\)。用 \(t=a+(b-a)/(1-n\sin^2\theta)\)，其中 \(n=(c-b)/(c-a)\)，模参数 \(m_e=n(d-a)/(d-b)\)，则 \(dt/\sqrt P=2d\theta/[\sqrt{(c-a)(d-b)}\sqrt{1-m_e\sin^2\theta}]\)。\(K_0,K_1,K_2,U\) 只需完全椭圆 \(K,E,\Pi\)，含二阶极点的 \(K_2\) 由 \(\partial_n\Pi\) 算出。具体初值、连接矩阵和五个原函数证书已[保存](../results/v8ellgm96.json)。

为绕开外侧根碰撞产生的表观奇点，在复 h 上半平面作分段直线，连接实目标 \(h_i\) 对应的 \(h_i+i h_i(1-h_i)/2\)，各点再垂直回到实轴。由
\[
 g(h+(1-h)v,t)=(1-v)g(h,t)+v g(1,t)+r(1-h)^2v(1-v)
\]
知沿路径 \(\Re g>0\)，这给出了无歧义的物理支。逐行通分，代入局部变量 \(h=h_*+\delta w\)，递推比较幂次。每步不超过到最近连接奇点距离的四分之一。[程序](../src/v8ellgm.py)用 96 次局部 Taylor 对七个 z 值 0.46、0.50、0.60、0.75、0.90、0.95、0.99 求解，五个分量与独立球级数的最大 \(|\Delta|/(1+|J|)\) 为 \(3.59\times10^{-41}\) 以内。输运每步取中点，误差数字为两种方法的差值，不是输运误差的证明。最初试用双精度 DOP853，到 0.95 时差已经增大到 \(3.46\times10^{-9}\)，0.99 步长过小，因而改为多精度递推。

## 3. 从原 CDR 迹交叉验证全部条件核

[有理核验](../src/v8ellcheck.py)从未置换的 RRg、RRq、RRi、RRs 开始。先按原始分母和颜色合并，得到 1854 行、615 个单项式及公共整数放大率 64。给定 \(v,t\)，将实不变量写为 \((X+Y\sqrt k)/d\)，用整数矩阵乘法求 120 个标号下的分子。随后逐项除以原始质量积，取二次域的有理部分即反射平均，再乘 \(U^2/H^3\) 和 \(1/12\)。在
\((t,v)=(2/5,3/8),(13/20,9/10),(1/2,1/1000)\)
处，和[公共有理核](../results/v8kernel.json.gz)逐色[严格相等](../results/v8ellcheck.json)。此处共用原始 CDR 迹，并不检验迹自身的物理来源。

[直接积分](../src/v8elltensor.py)把原始标号的单项式和质量积按整数索引分组，按各自逆质量加和，不作公共通分。用平面三角形的余弦定律重建两次反射，\(v\) 做 Gauss–Legendre，\(t\) 做第一类 Gauss–Chebyshev。[六色同时检验](../results/v8elltensor.json)在 \(20\times28,36\times48,56\times80\) 节点下对[椭圆解](../results/v8period.json)的最大缩放差依次为 \(6.76\times10^{-9},3.14\times10^{-15},1.26\times10^{-15}\)。双精度直接核以 long double 累加，仅计节点与浮点误差的观测差异。

## 4. 统一维数延拓及全部六色的首阶检验

固定其余外坐标，记 \(R_\epsilon=U^2\mathcal M(s,4-2\epsilon)/H^3\)，含所有标号与颜色，只在本节以 \(U=v(1-v)\) 表示能量因子。定义
\[
 I_\epsilon=\int_0^1 dv \int_b^c \frac{t^\epsilon\,dt}{P^{1/2+\epsilon}}
 (U/H)^{-2\epsilon}\langle R_\epsilon(v,t,y)\rangle,
 \qquad (1+y)/2\sim\mathrm{Beta}(-\epsilon,-\epsilon).
\]
不含只依赖外变量和维数的额外常数。外层减除使用时须另乘它们，并展开到需要的阶数。

**一般的解析级数**　先在 \(\Re\epsilon<0\) 时置 \(Y=y^2,\ X=(t-b)/(c-b)\)。反射平均
\(\widetilde R_\epsilon=[R_\epsilon(+\sqrt Y)+R_\epsilon(-\sqrt Y)]/2\)
中奇次根号抵消，余下是 \(v,t,Y\) 的有理函数，因为 \(w^2=P/(4t^2)\) 有理。除出
\[
 (c-b)^{-2\epsilon}\mathrm B(1-2\epsilon,1-2\epsilon)
 \mathrm B(1/2-\epsilon,1/2-\epsilon)
\]
后，只需对
\[
 H^{2\epsilon}t^\epsilon[(t-a)(d-t)]^{-1/2-\epsilon}\widetilde R_\epsilon
\]
取独立 Beta 平均。三个参数对按 \(v,X,Y\) 依次为
\((1-2\epsilon,1-2\epsilon),(1/2-\epsilon,1/2-\epsilon),(1/2,-\epsilon)\)。
对任意一轴令 \(m_j=\langle T_j(2x-1)\rangle_{\alpha,\beta}\)。将
\(x^\alpha(1-x)^\beta T_j(2x-1)\) 求导积分给出
\[
 m_0=1,\quad m_1=\frac{\alpha-\beta}{\alpha+\beta},\qquad
 (j+\alpha+\beta)m_{j+1}=2(\alpha-\beta)m_j+(j-\alpha-\beta)m_{j-1}.
\]
在 \(\epsilon=0\) 的小闭圆盘里每步两项系数的绝对值和至多 \(1+C/j\)，故矩统一至多多项式增长。非退化内点要求 \(a<b<c<d,\ b>0\)，剥去 \(v,1-v\) 软因子后的分母在闭立方体上无零点。样本满足这些条件，各非探测边的正下界也可由
\((\sqrt{r_iq_j}-\sqrt{r_jq_i})^2/T>0\)
获得。于是光滑部分在某个复椭圆直积内解析，Chebyshev 系数几何下降。逐项乘三个矩得到局部一致收敛级数，因而可解析延拓并逐阶求导。三个轴各用 \(n\) 个第一类节点做插值时，高频折回低频的误差仍受几何尾乘多项式控制。该证明**没有**给出覆盖全部未分辨外边界的统一椭圆半径。

**独立计算首阶**　[直接程序](../src/v8elltensor.py)只在 CDR 迹中取 \(\epsilon^0,\epsilon^1\) 两项。对测度，端点半和乘
\[
 \log(t/P)-2\log(U/H)
\]
之外，将 \(u=(1+y)/2\) 处 \(R_0\) 减去其端点线性插值，再乘 \(-1/[2u(1-u)]\) 积分。用 \(v\) 的移位 Legendre 展开精确处理 \(\log U\) 矩，第零项为 \(-2\)，其余为 \(-(1+(-1)^j)/[j(j+1)]\)。令 \(t=\mu+\Delta\cos\theta\)，则 \(-2\log\sin\theta=2\log2+2\sum_{j\ge1}\cos(2j\theta)/j\)。用这些矩修正权重即可避免直接离散端点对数。

[三组网格](../results/v8elleps.json)的末两组为 \(28\times42\times16\) 与 \(40\times56\times22\)，最后一个维数为线性插值余项的内点数。全部六色最大缩放差 \(5.75\times10^{-8}\)。下表为后一组结果，列出的末位不代表严格精度。

|颜色|迹导数|测度与方位导数|合计|
|---|---:|---:|---:|
|FFF|−176235.20932|995042.72619|818807.51686|
|FFA|−40799.50272|131948.60657|91149.10385|
|FAA|−19548.23956|58088.51720|38540.27764|
|FFf|−21227.23010|100146.19840|78918.96830|
|FAf|−3005.03883|4494.94444|1489.90561|
|S|−21.40331|123.13826|101.73495|

另用[三轴 Gauss–Jacobi](../src/v8elljac.py)在 \(\epsilon=-j/1000,\ j=1,2,3,4\) 保留完整测度但冻结四维迹，以四阶后向差分检验表中第三列。对照[结果](../results/v8elljac.json)的最大缩放差为 \(4.80\times10^{-9}\)。这一检查共用相同的原始迹和标号映射，单独检验扭曲权与反射平均。第三条路线用[上述三轴矩](../src/v8ellbeta.py)及复步长 \(10^{-20}i\) 单独重算测度导数。
[两组节点](../results/v8ellbeta.json)从 \(14\times20\times6\) 到 \(24\times32\times12\)，对第三列的最大缩放差从 \(2.57\times10^{-4}\) 降到 \(1.19\times10^{-7}\) 以内。上述三套求值均属固定非退化内点，无法据此推断 \(d=4\) 与全部外积分可交换。

## 复算

已有本轮公共核和椭圆表后，在项目目录设置 README 中的 PYTHONPATH，再运行

~~~bash
python src/v8ell.py
python src/v8ellgm.py
python src/v8ellcheck.py
python src/v8elltensor.py
python src/v8elltensor.py --eps
python src/v8elljac.py
python src/v8ellbeta.py
python tests/v8ell_test.py
~~~

快速回归只需最后一行，前面的全套复算在本环境约五分钟。下一步应先查 \(r_iq_j=r_jq_i\) 邻域和 \(b=c,\ a=b\) 等根碰撞处的极限，分离主软共线项后再确定局部有统一半径的扇区。不可把表中首阶数值直接当作全部五体有限项。
