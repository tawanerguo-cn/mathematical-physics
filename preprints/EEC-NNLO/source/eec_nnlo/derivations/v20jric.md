# 五分母链 \(N=(0,1,3,7,15)\) 中收缩第 1 号线的三角

这里计算裸 \(A_{3,\mathrm{RV}}\) 的一个分支，取 \(b=-\epsilon\)。[汇总表](../results/v20jric_answer.json) 的每条记录给出原始 \((\mathrm{color},E)\) 的 \(b^{-6},\ldots,b^1\) 八个精确系数。该表只含第 1 号线的收缩项。合并原五分母族时，需把同一键的其他收缩项分别加入一次。没有乘 16，也没有把 b 换成 \(\epsilon\)。

## 选取的输入与坐标

[五分母输入程序](../src/v20jpent_full.py) 的 primitive 对三个探测器均返回空余项时，选入该原始族。满足此条件的共有 15 族。表中每一串数字按括号所示分别代表掩码，重复掩码保留。

|颜色|外部分母 E|
|---|---|
|FFF|\((3,6,7),(3,6,9),(3,7)\)|
|FFA|\((3,3,7),(3,6,7),(3,6,9),(3,7)\)|
|FAA|\((3,3,7),(3,6,7),(3,6,9),(3,6,12),(3,7),(6,6,7),(6,6,14),(6,12,14)\)|

输入使用 fullterms(color,E,1,det)，其中 det 的 \(0,1,2\) 对应原标签的 \(12,02,01\)，程序索引 \(j=2-\mathrm{det}\)。直接高斯迹项与测量分部积分产生的 Gram 项均包含在内，\(\eta!\) 已在输入中。对于相同的 E，逐一比较三个探测器的所有幂次、Feynman 参数和 b 有理系数。仅在每一项精确成相同比例时共用计算，得到 [9 个代表](../results/v20jric_reps.json)。例如 \((3,6,7)\) 的 FFF 与 FFA 系数相反，同一个 E 的 FAA 需单独计算。

沿用[裸 RV 的坐标与极角归一化](v20rvjet_guide.md)，记 \(\rho=1-tu\)，有
\[
 p=1-t,\quad q=t(1-z),\quad f=tz,\qquad
 x=\frac{(1-t)w}{\rho},\quad y=\frac{(1-t)(1-w)}{\rho},\quad
 r=\frac{t(1-u)}{\rho}.
\]
测量把 \(x,y,r\) 的整数幂分别增加 \([j\ne2],[j\ne1],[j\ne0]\)。归一化因子为
\[
 \frac{e^{-3\gamma_E b}\cos(\pi b)}
 {2(1+b)\Gamma(1+b)^2}.
\]

## Feynman 参数

收缩后保留的内部掩码为 \(0,3,7\)。令 \(a=\alpha_0,\ \lambda=\alpha_2/(1-a)\)，指数 \(\nu=(n_0,i,k)\)，并令 \(n=i+k,\ c=1+n_0-A,\ s=2+n-A\)。利用
\[
 {\cal F}=a(1-a)(1-t\lambda),\qquad
 \Lambda=a+r(1-a)\lambda
\]
对 a 积分，得到
\[
 \Gamma(A-b)B(c+b,s+b)
 \int_0^1\lambda^i(1-\lambda)^k(1-t\lambda)^{b-A}
 {}_2F_1(1+\eta,s+b;c+s+2b;1-r\lambda)\,d\lambda .
\]
以 \(H_{c,d}(z)={}_2F_1(1,c+d;c+1;1-z)\) 表示 Gauss 函数。按[双质量三角的推导](v20rvjet_exact.md)第 2 节的位移公式，
\[
 H_{c+1,d}=\frac{c+1}{(c+d)(1-z)}(H_{c,d}-1),
\]
可把一般项约到 \(H_{2b,-b}\)。[这里的增补程序](../src/v20jric.py) 还需要处理 \(A=0,\eta=0,\nu=(0,0,0)\) 的迹项以及 \(A=0,\eta=1,n=1,n_0=0\) 的导数项。对于前者直接使用 lam(0,1,1)。对于后者，记 \(H=H_{1+n+2b,-b}\)，则 Gauss 核为
\[
 -\frac{2+n+2b}{1+n+b} H'(r\lambda).
\]
令 \(P=\lambda^i(1-\lambda)^k\)，对 \(\lambda\) 分部积分有
\[
 \begin{aligned}
 r\int_0^1 P(1-t\lambda)^b H'(r\lambda)\,d\lambda={}&
 [P(1-t\lambda)^b H(r\lambda)]_0^1\\
 &-\int_0^1 P'(1-t\lambda)^b H(r\lambda)\,d\lambda\\
 &+bt\int_0^1P(1-t\lambda)^{b-1}H(r\lambda)\,d\lambda .
 \end{aligned}
\]
其中 \(H(0)=(1+n+2b)/b\)。两端贡献分别保留，随后将各有理积分还原到六个分量
\[
 1,\ g_2(1),\ g_1(1),\ Y_{2,1},\ Y_{3,1},\ Y_{3,2},
 \qquad
 g=(1-t\lambda)^b(H_{2b,-b}(r\lambda),1)^T,\quad
 Y_i=b\int_0^1\frac{g\,d\lambda}{\lambda-c_i},
 \quad (c_2,c_3)=(1/t,1/r).
\]

## 二重角极点与 Gram

记
\[
 m=u+w-2uw,\quad d^2=4u(1-u)w(1-w),\quad
 D=u-w,\quad E_z=1-u-w,\quad
 \Delta=d^2-(z-m)^2=-z^2+2mz-D^2.
\]
Gram 为 \(-[t(1-t)/\rho]^2\Delta\)，所以每个逆 Gram 的有理系数含 \(-1/4\)，并给 \(u,1-u,w,1-w\) 各引入一个负幂。余下的 \(d^2/\Delta\) 交给角矩。设平均按 \(\Delta^{b-1/2}\,dz\) 在 \(m-d<z<m+d\) 上归一化，令
\[
 a_z=-3b[j=2],\quad c_z=-3b[j=1],\quad L=z^{a_z}(1-z)^{c_z},\quad
 M_k=\langle z^k L\rangle,\quad
 H_k=\langle z^k Ld^2/\Delta\rangle,\quad Z=E_z\langle L/(1-z)\rangle .
\]
原角程序已有 \(M_{-1},M_0,Z\) 及相应 Gram 矩。对 \(\Delta^{b+1/2}L/z\) 求导后积分，利用 \(\Delta/[z(1-z)]=1-D^2/z-E_z^2/(1-z)\)，补出
\[
 M_{-2}=\frac{\big[(2a_z+2b-1)m+c_zD^2\big]M_{-1}
 -(2b+a_z+c_z)M_0+c_zE_z Z}{(a_z-1)D^2},\qquad
 H_{-2}=\frac{2mH_{-1}-H_0-d^2M_{-2}}{D^2}.
\]
这些等式先在端点导数可积的范围内成立，再作亚纯延拓。所有非负次 \((1-z)^q\) 用有限二项式展开。

## 最后一层的权六矩

[约化程序](../src/v20jric_reduce.py) 依次对 \(w,u,t\) 做 Euler 分部积分，沿用 [i1 角系统](../src/v20rvjet_ix.py) 和[移动根分解](../src/v20rvjet_ireduce.py)。每次积分采用含 b 的对数矩。在余下幂 \(n\ne-1\) 时，把
\[
 -b\big[(n+1)I+bW\big]^{-1}M
 =\sum_{\ell\ge1}\frac{(-b)^\ell W^{\ell-1}M}{(n+1)^\ell}
\]
的矩阵乘积按根和 n 的符号共用。合并 w 层时逐个检查 \(1-2u\) 的负幂可整除消去。三次对数矩给出 \(b^{-3}\)，显式有理系数另向右移三位保存。若表中一行的有理系数幂为 n、正则 Gamma 商与末端矩的乘积幂为 h，则最终幂为 \(n+h-6\)。所有输出行 \(n\ge1\)，故 \(h\le6\) 足够。

[末端程序](../src/v20jric_exact.py) 中 t 的三个根为 \(0,1,1/2\)。令 \(y=2t-1\)，根变为 \(-1,1,0\)。折线从 \(-1\) 经过 0 到 1，左右两段由交错 Euler 字给出，穿过原点的小半圆在连续 \(2m\) 个零字母处贡献实部 \((-1)^m\pi^{2m}/(2m)!\)，端点切向坐标缩放带来 \(\pm\log2\)。保留原系统的 t 初值，包括 \(j=1\) 在 \(t\to0\) 时移动根碰撞产生的分支。前六层权 \(0,\ldots,5\) 沿用旧表，补算权六，同时检查两端零特征空间的投影和三项总导数关系。

## 另有五线余项的 33 族

[另表](../results/v20jric_more.json) 列出其余 33 族已经生成的第 1 号线收缩。这里的 \(A_{3,\mathrm{RV}}\) 仅指这些收缩的贡献。对每族标明三个测量对仍有多少五线余项，余项的系数尚未包括在这张表中。逐族结果文件名均为 v20jric_颜色_掩码序列_cut1.json，掩码之间用下划线连接。

对含 \(q^{-1}\) 的幂次，先用
\[
 \frac1{qf}=\frac1t\left(\frac1q+\frac1f\right)
\]
拆分可能同时出现的 \(f^{-1}\)。只要存在 \(q^{-1}\) 或 \((1-y)^{-1}\)，便作 \(x\leftrightarrow y,\ q\leftrightarrow f,\ w\leftrightarrow1-w,\ z\leftrightarrow1-z\)，同时将探测器 12 和 02 对换。此变换保持 \(p,r,\Lambda,\mathcal F\) 和 Gram 不变。此后 \((1-y)\) 只有非负整数幂，用 \(1-y=x+r\) 展开。再将 \(1-r=(1-t)/\rho\) 计入外部权。[坐标转换程序](../src/v20jric_extra.py) 先合并变换后的权再约化，故这些中间表的 j 标号对应转换后的坐标，三种 j 加总才是原始测量总和。

## 核验

[局部积分对照](../results/v20jric_check.json) 对第一批 15 族用到的 11 种 Feynman 核和 53 种角核作独立积分。取 \(b=9/8,13/9\)，各取两个内点，合计 256 次。Feynman 核直接按原 Gauss 函数自适应积分，与六个基分量的积分线性组合相比，最大 \(|x-y|/(1+|y|)\) 约 \(2.17\times10^{-13}\)。角核用 180 点 Gauss–Jacobi 积分。逆 Gram 项直接改用指数 \(b-3/2\) 和归一化比 \(2b/(2b-1)\)，最大归一差约 \(3.30\times10^{-12}\)。

[换向核验](../results/v20jric_reflection.json) 对 FFA 的 \((3,6,7)\) 输入 745 项中的 442 项先交换 0、1 两腿，重新约化，再与未换向的 303 项合并。所得八个最终系数与原坐标逐项符号相等。两种计算共用末端对数矩。这些对照检验核心积分及换向，不构成独立计算完整五线积分的证据。

后 33 族原有 13,998 项，换向合并后有 13,316 项。取 \(b=2/3,4/3\)，测量中 \(-3b\) 为整数，可以只用有理数在两个内点[对照换向前后的整体权](../results/v20jric_chartcheck.json)。保留原标签两种朝向之和，比较对象包括探测器幂、Gram、Jacobian 和按 \((\nu,\eta,A)\) 分组的系数。全部 526 项之差为零。两张表联合的 48 个第 1 号线收缩中，个别族的 \(b^{-5}\) 系数非零，在同色求和后全消，\(b^{-4}\) 在 FFF、FFA、FAA 中分别为 \(6/5,-539/576,409/1440\)。

## 复算

在 eec_nnlo 目录单线程运行以下命令。约化与末端程序优先读取同名的已有中间表，若该表缺失就从输入重新生成。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20jric_reduce.py
python src/v20jric_exact.py
python src/v20jric_check.py
python src/v20jric_reflect.py
python src/v20jric_extra.py
python src/v20jric_more.py
python src/v20jric_chartcheck.py
python tests/v20jric_test.py
python tests/v20jric_more_test.py
~~~
