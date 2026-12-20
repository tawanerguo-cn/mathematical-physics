# 1+3 分离型实虚图的全角积分

本节从 [v4 圈表](v4loop.md) 出发，采用 Born 归一、CDR、\(a=\alpha_s/(2\pi),\ b=-\epsilon,\ h=1+b,\ Q=\mu=1\)。只含裸 RV 的一部分，未加四体 UV 反项。按原始外部掩码和圈终掩码连边，选两个探测器分属不同分量的行。所有这种图都是一条孤立腿和一个三体分量。[扫描](../src/v19rv.py) 取到 304 行，乘三个跨分量对，覆盖 [v18](v18rv.md) 的 10002 个非无标度行与对中的 912 个。不能将这个和值再次加到整色或已有的 Fff 上。

## 抽离角函数

162085 个原分子项都只含一次孤立动量，包括通过圈线性位移出现的情形。圈 Laplacian 不改变这个次数。因而 [v18 的单腿投影](v18split.md) 可直接使用。在三体静系，先除以三体总质量，置三条内部无量纲边 \(p,q,r\) 之和为一，跨边 \(s_{0i}\) 换成 \(\frac12\sum_{j\ne i}s^B_{ij}\)，0 指孤立腿。这个替换来自三条测量的加权角平均。其余因子只依赖内部不变量。三体质量平方 y 现在服从 Beta(2h,2h)。在第 m 次圈下降后，外、内传播子总幂减分子幂为 \(2-h\)，另扣除跨边一次，所以保留 \(y^{h-3}(1-y)\)。与五体的 Beta(3h,2h) 乘 \(y^{-3}(1-y)\) 相比仅有归一不同。

令 \(I_c\) 为下节的内部标量和。用无序对 \(x_i x_j/2\)，任意开角输出为
\[
 R_c(z,h)=I_c
 \frac{e^{-3\gamma_E b}\cos(\pi b)\Gamma(2h)\Gamma(h)^3}
 {h\Gamma(4h)\Gamma(3h)}
 \frac{B(3h,2h)}{B(2h,2h)}
 \frac{[z(1-z)]^{h-1}B(2h+2,4h-2)}
 {B(3h,2h)B(h,h)}
 {}_2F_1(2h+1,2h+2;6h;z).
\]
第一项 Gamma 比含四体相空间体积和 v4 圈图前因子。C 参数权在一般 h 对末尾角函数积 \(6z(1-z)\)，使用 [v18 两端解](../src/v18weight.py)。未插值任何外部角表。

## 统一标量

将三腿按圈掩码的增长顺序编号 1、2、3，选 \(p=s^B_{12},q=s^B_{23},r=s^B_{13}\)。[归并表](../results/v19rv.json.gz) 每条记录为颜色、链中每次新增的腿数 k、下降次数 m、圈参数指数 \(\nu\)（补零至四项）、内部边指数 \((P,Q',R)\)、时空维数的幂、精确有理系数。下降与平移按 [v4](v4loop.md) 先做，表中已含 \(1/m!\)、负号和原行乘数。以 \(D=2h+2\) 代入。9095 个系数仅需 849 个不同的标量。令
\[
 N=1+|k|,\quad A=N-2-m-b,\quad
 (d_p,d_q,d_r)=(h+P,h+Q',h+R),\qquad S=\sum d_i .
\]
这里 \(|k|\) 是元组长度。基准定义为
\[
 \frac{\Gamma(3h)\Gamma(A)}{\Gamma(h)^3}
 \int_{\Delta_2}p^{d_p-1}q^{d_q-1}r^{d_r-1}dp\,dq
 \int_{\Delta_{N-1}}\prod_{i=0}^{N-1}\alpha_i^{\nu_i}\,{\cal F}^{-A}d\alpha .
\]
两处单纯形均含单位和约束。以下各式均须乘
\[
 K=\frac{\Gamma(3h)}{\Gamma(h)^3\Gamma(N+|\nu|_1-2A)} .
\]

1. 对 \(k=(2),(3),(1,1)\)，有 \({\cal F}=\alpha_0\alpha_{N-1}p^\delta\)，其中仅 (3) 的 \(\delta=0\)，其余为一。答案除 K 是
\[
 \Gamma(A)\Gamma(\nu_0+1-A)\Gamma(\nu_{N-1}+1-A)
 \prod_{i=1}^{N-2}\Gamma(\nu_i+1)
 \frac{\Gamma(d_p-\delta A)\Gamma(d_q)\Gamma(d_r)}
 {\Gamma(S-\delta A)} .
\]
2. 对 \(k=(2,1)\)，\({\cal F}=\alpha_0(\alpha_1p+\alpha_2)\)。反序的 (1,2) 已换标。对 \(k=(1,1,1)\)，
\({\cal F}=\alpha_0\alpha_3+\alpha_0\alpha_2p+\alpha_1\alpha_3q\)。
用 Mellin–Barnes 将每个带内部边的项相对常数项展开，指数为 s 或 t。两处 Dirichlet 积分产生公共
\(\Gamma(A+s+t)/\Gamma(S+s+t)\)（三角令 t=0），恰有 \(S-A=4h\)。插入 Beta 积分变量 x，使两个轮廓分离。每条轮廓严格求得
\[
 J(B,C,E;x)=\int\frac{ds}{2\pi i}\,x^s
 \Gamma(-s)\Gamma(B-s)\Gamma(C+s)\Gamma(E+s)
 =\frac{\Gamma(C)\Gamma(E)\Gamma(B+C)\Gamma(B+E)}
 {\Gamma(B+C+E)}
 {}_2F_1(C,E;B+C+E;1-x).
\]
将 \(\Gamma(B-s)\Gamma(E+s)\) 用正半轴 Beta 积分，余下两 Gamma 给 \((1+xt)^{-C}\Gamma(C)\)，再换 \(t=u/(1-u)\) 即证。可先取独立的 A、边幂和参数幂在绝对收敛域，使轮廓稍偏零的左侧，再亚纯延拓。不可直接把 UV 发散项当作实积分。

定义
\[
 {\cal L}[g]=\frac1{\Gamma(4h)}\int_0^1x^{A-1}(1-x)^{4h-1}g(x)dx .
\]
三角答案除 K 为
\[
 \Gamma(1+\nu_0-A)\Gamma(d_q)\Gamma(d_r)
 {\cal L}[J(1+\nu_2-A,1+\nu_1,d_p;x)] .
\]
盒图答案除 K 为
\[
 \Gamma(d_r){\cal L}[J(1+\nu_3-A,1+\nu_2,d_p;x)
 J(1+\nu_0-A,1+\nu_1,d_q;x)] .
\]
这就把所有剩余角、能量和圈参数化成同一种一维积。实际求值已解析消去该积分。在 \(x<1/2\) 用
\[
 J=\Gamma(C)\Gamma(E)\Gamma(B){}_2F_1(C,E;1-B;x)
 +x^B\Gamma(B+C)\Gamma(B+E)\Gamma(-B){}_2F_1(C+B,E+B;1+B;x)
\]
展开，另一半用原函数的 \(1-x\) 级数。把边权一起相乘，逐项以 \(2^{-s}/s\) 积 \(u^{s-1}\)。在避开极点的紧集上两侧均几何衰减。该无限和与给定 Gamma 因子确定解析分支。[数值实现](../src/v19rv_integral.py) 采用 acb 及有限截断，输出取中点，没有严格尾界。

## 求值与复核

[九角和第一矩](../results/v19rv_answer.json) 逐色保存 b 的 −6 至零次。两次复圆分别为 20 点、半径 .024、76 阶和 28 点、半径 .014、106 阶。最大缩放差小于 \(4.06\times10^{-17}\)，仅检验内部稳定性。C 权 FAA、FFA 的四极数值为 −0.3125、−0.625，六色常数依次为 FFF 175.454846，FFA −837.340873，FAA −60.362980，FFf 201.356065，FAf −54.872476，Fff 8.555556。它们是带极点子和的有限系数。

[独立精确投影](../src/v19rv_exact.py) 在 D=10 先除公共 \(\Gamma(-b)\)，从未换标迹直接以 v4 的圈多项式积分，再精确对三个内部不变量积分。和 \(b=3+10^{-30}\) 的本解除去同一因子比较，16 组色与圈分母数[最大缩放差](../results/v19rv_exact.json) 小于 \(1.39\times10^{-17}\)。FFf 盒图在换标合并后消失，初版比较键集合曾因此报错，保留原始迹直接为零的检验。此检验不涉及外层角函数。

[非整数维数值核验](../src/v19rv_check.py) 对盒图 \(\nu=(0,1,1,1),P=Q'=R=1\) 取 \(\alpha_0=Yt,\alpha_1=Y(1-t),\alpha_2=(1-Y)(1-u),\alpha_3=(1-Y)u\)。直接积掉 Y 的 Beta 函数后，以 \(q=(1-p)v\) 用四重 Gauss–Jacobi 计算。h=2.61 和 2.86 的 64 阶[相对差](../results/v19rv_check.json) 分别为 \(1.99\times10^{-9},8.58\times10^{-11}\) 以内。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v19rv.py && python src/v19rv_run.py
python src/v19rv_exact.py && python src/v19rv_check.py
python tests/v19rv_test.py
~~~
