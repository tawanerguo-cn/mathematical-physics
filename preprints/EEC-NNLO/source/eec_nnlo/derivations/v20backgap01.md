# 背对背 RR 双留数的同端点三腿簇

[主表](../results/v20backgap01.json)给出 \(b^{-4}\) 至 \(b^0\) 的同端点贡献，采用 [RR 快度变量](v20backrad.md) 的 \(b=-\epsilon,\ h=1+b\)。表中键 3、2 分别对应首幂和次幂，尚未逆 Mellin、转换测量因子或乘整体归一化。源表已合并自由间隔 01 与 23，外层换图补偿另列。这里所有积分都带 \(e^{-2\gamma_E b}\)，即在平移后的 Gamma 比中删掉 Euler 常数项。给另一层装配的公共乘数是 \(e^{-\gamma_E b}/[2h\Gamma(h)]\)。

## 横向约化

取 \(l=D_0,\ r=D_1,\ 0<l,r<\infty\)。其余两条间隔的留数已由 [双截面程序](../src/v20backrrone.py) 取出。用
\[
 X=t_1^2,\quad Y=t_2^2,\quad Z=t_3^2,\quad P=t_1+t_2=e-t_3,\quad s=P^2,\quad e^2=1 .
\]
定义
\[
 D=1+r,\quad T=1+lD,\quad A=Y+r X,\quad C=D A-rs,\quad E=A+l C .
\]
对 [首幂](../results/v20backrrone_01_3.json) 2002 行、[次幂](../results/v20backrrone_01_2.json) 33758 行分别取
\[
 \operatorname{FP}_{\eta=0}\int l^{a\eta}r^{c\eta}
     \,d\log l\,d\log r\ \frac{d^{2h}t_1d^{2h}t_2}{\pi^{2h}}
     \,T^{-2b}\mathcal R_k .
\]
\(\mathcal R_k\) 的指数顺序为 \(X,Y,Z,2t_1\cdot t_2,2t_1\cdot t_3,2t_2\cdot t_3,l,r,1+l,1+lr,D,T,E,C\)。采用全体六种调节量排列的平均，方向 \((a,c)=(1,-1),(1,2),(3,-1),(3,4)\) 重数分别为 \(2,2,1,1\)。每行均取同样的平均，原表单行中的方向在这一步不再使用。

第一步先投影 \(2t_i\cdot t_3\)。这两条边的总幂至多为 1。取
\[
 2t_1\cdot t_3\longmapsto
 \frac{s+X-Y}{2s}(1-Z-s),
\]
另一项交换 X 和 Y。因为除这一个内积外，内部张量只依赖 X、Y、s，这个替换由绕 P 的旋转不变性直接得到。再提出 \(t_1,t_2\) 的公共尺度 \(\sqrt{s}\)，在内部积分中设 \(s=1\)。若余下的 s 次数为 \(m+h\)，其中 h 来自内部测度，外积分给
\[
 \int\frac{d^{2h}t_3}{\pi^h} Z^q s^{m+h}=G(-q,-m-h),
\quad
 G(i,j)=\frac{\Gamma(h-i)\Gamma(h-j)\Gamma(i+j-h)}
 {\Gamma(i)\Gamma(j)\Gamma(2h-i-j)}.
\]
\(q\ge0\) 的无尺度项给零。先对传播子指数作普通延拓，最后再取整数幂。

用 \(D E=T C+r\) 分开 E、C 的共同分母。利用 \(C=D(Y+rX)-r,\ E=T(Y+rX)-lr\) 消去一条 X 或 Y 分母。若要互换两条腿，同时作
\[
 l\longmapsto lr,\quad r\longmapsto 1/r,\quad
 D\longmapsto D/r,\quad E\longmapsto E/r,\quad C\longmapsto C/r^2.
\]
这只交换平均中的 \(c\) 和 \(a-c\)。余下三种内部积分为 G、\(D^{2i-2h}G(i,j)\) 和
\[
 I_{mn}=\int\frac{d^{2h}t_1}{\pi^h} X^{-m}E^{-n}.
\]
其中 \(m\) 可非正，\(n\ge1\)。将两个分母合并，有
\[
 I_{mn}=D^{m-h}T^{m-h}(1+l)^{h-m-n}
 \frac{\Gamma(m+n-h)\Gamma(h-m)}{\Gamma(n)\Gamma(h)}
 {}_2F_1(h-m,m+n-h;h;\theta),\quad
 \theta=\frac{T}{D(1+l)}.
\]
[横向程序](../src/v20backgap01.py) 采用另一条路径。写 \(\alpha=TD,\ \gamma=1+l\)，分部积分给
\[
\begin{aligned}
 n\gamma I_{m,n+1}&=n\alpha I_{m-1,n+1}-(2h-2m-n) I_{mn},\\
 m\gamma I_{m+1,n}&=m I_{m+1,n-1}+\alpha(m+2n-2h)I_{mn}
                 -2nTr I_{m,n+1}.
\end{aligned}
\]
无 E 的积分为零。\(m\le0\) 时用中心 \(P/D\) 平移后的各向同性矩。只需保留 \(I_{11}\) 和一次有质量的单线积分。

## 两个能量积分与调节量的有限部

设 \(x=l/T=tu,\ y=lr/T=t(1-u),\ z=1/T=1-t,\ R=1-y\)。本节 z 只是能量坐标。测度是 \(dt\,du/[t(1-t)u(1-u)]\)。G 型母项带 \(z^{2b}\)，C 型带 \(u^{2b}z^{2b}\)。E 型取
\[
 F={}_2F_1(b,1-b;1+b;u/R),\quad H=(1-u/R)^b,\quad W=(u z^2 R)^b .
\]
最后一型的两个母项满足
\[
\begin{aligned}
 b^{-1}d(WF)&=2WF(d\ln z+d\ln R)
               +WH\,[d\ln u-d\ln(1-u)-d\ln z],\\
 b^{-1}d(WH)&=WH\,[d\ln u+d\ln(1-u)+3d\ln z].
\end{aligned}
\]
三种类型都再乘 \(t^{a\eta}z^{-a\eta}u^{(a-c)\eta}(1-u)^{c\eta}\)。令 \(\eta=\tau b\)。先对 u 在 \(0,1,1/t,1-1/t\) 的简单分母上约化，再对 t 在 \(0,1,2\) 上约化。两层积分的递推复用 [Euler 分部积分](../src/v20rvjet_apush.py) 和 [交错 Euler 和](../src/v20rvjet_afinal.py)。每个端点需要一份 \(1/b\)。第一层在 \(\tau=0\) 的逆矩阵最多有单极。第二层的起点作用在实际边界向量上等于 \(a\tau\)，终点的逆矩阵在该处正规。因此保留 \(1,\tau,\tau^2\) 三个分量即可得到 \([\tau^0]\)。[能量程序](../src/v20backgap01_energy.py) 用上三角块矩阵直接计算这三列，没有用调节量的数值极限。

[独立检验](../results/v20backgap01_check.json) 将 \(I_{mn}\) 的分部积分及下节的 Gauss 函数递推同直接超几何值比较，取三组正参数和 55 位工作精度，294 个结果的最大缩放差为 \(4.53\times10^{-52}\) 以内。另对单位多项式权的 G、C、E 两层矩检查常数和一次项。G、C 的一次项为 \(-2,-4\)，E 的 F、H 两项分别为 \(2\zeta_2-5,-5\)。


另取 \(dt\,du/[t(1-t)u(1-u)]\) 作权，此时有真正的双端点极。G、C 以及 E 中的 H 直接为两个 Beta 函数的乘积。三个方向、三个母项的 Laurent 展开分别检查五阶，共 45 个精确系数，全部相等。

## 镜像后的单间隔补偿

[镜像表](../results/v20backgap01_log.json) 算的是合并两张图后
\[
 -\tfrac14[\log(XY)]\,[l^0]\mathcal R_k T^{-2b}
\]
的横向和 r 积分。式中方括号内的对数是乘子，取常数项作用在包含 \(T^{-2b}\) 的完整核上。它补偿 23 转成 01 时在 \(l=0\) 一侧的横向尺度，源表对两测量方向已取对称平均。其它单截面、双截面补偿由总装配程序处理。若 l 次数为 \(-1\)，还必须展开到相对一阶。令
\(L=1+l,\ B=1+lr\)，则
\[
 [l]\ L^{a}B^d T^{p-2b}E^q
 = A^q\big[a+dr+(p-2b)D+qC/A\big].
\]
这里 \([l]\) 取一次系数。用 \(C=DA-rs\) 分解 A、C 的乘积。

为使内部无尺度项的导数也被保留，先给 X、Y 的两个分母次数同时加 \(\sigma b\)，再取 \([\sigma^1]/(4b)\)。因此外层 \(s^{m+h}\) 也相应变成 \(s^{m+h-2\sigma b}\)。这一层不宜先把原来的 X、Y 非负整数幂当作无尺度积分删去。

### Schwinger 参数的一重消去

在单位 \(s=P^2=1\) 上取 \(X^{-i}Y^{-j}H^{-n}\)，其中 \(i=i_0+\sigma b,\ j=j_0+\sigma b\)，\(H=A\) 或 C。下表只对 \(n\ge1\) 使用，\(n=0\) 直接算 G 泡和 r 的 Beta 函数有限部。令 \(N=i+j+n\)。固定 H 的 Schwinger 参数为 1，另两参数为 U、V，则
\[
 \frac{\Gamma(N-h)}{\Gamma(i)\Gamma(j)\Gamma(n)}
 \int_0^\infty dU\,dV\
 U^{i-1}V^{j-1}\mathcal U^{N-2h}\mathcal F^{h-N},
 \quad
 \begin{array}{c|cc}
 H&\mathcal U&\mathcal F\\\hline
 A&U+V+D&(U+r)(V+1)\\
 C&U+V+D^2&UV+U+r^2 V
 \end{array}
\]
是原角积分。记 \(m=1\) 或 2 分别对应 A、C。用
\[
 t=r/(1+r),\quad V=D^{m-1}w/(1-w),\quad P_0=1-tw,\quad Q_0=1-t(1-w).
\]
积掉 U 后得到
\[
 \frac{\Gamma(N-h)\Gamma(h-i)}{\Gamma(h)\Gamma(j)\Gamma(n)}
 \int_0^1 dw\ f_m(t,w)\ {}_2F_1(i,2h-N;h;\theta).
\]
其中
\[
 \begin{aligned}
 \theta&=\frac{1-t}{P_0 Q_0^{m-1}},&
 1-\theta&=\frac{t^m w^{m-1}(1-w)}{P_0 Q_0^{m-1}},\\
 f_1&=t^{h-j-n}(1-t)^{h-i}w^{j-1}(1-w)^{h-j-1}P_0^{N-2h},\\
 f_2&=t^{2(h-j-n)}(1-t)^{h-i+n}w^{h-n-1}(1-w)^{h-j-1}
     P_0^{N-2h} Q_0^{-i}.
 \end{aligned}
\]
外层还应乘单项式的 \(r^\alpha D^\beta\) 和 \(dt/[t(1-t)]\)。

### 两个调节量与边界常数

[整数移位](../src/v20backgap01_log.py) 把 Gauss 函数化成
\[
 F={}_2F_1(\sigma b,2(1-\sigma)b;1+b;\theta),\qquad
 V_*=\frac{\theta\,\partial_\theta F}{\sigma b}.
\]
此处 \(V_*\) 与 Schwinger 参数 V 无关。令 \(\mathbf Y=(F,V_*)^T\)，则 \(d\mathbf Y/b=(M_0\,d\ln\theta+M_1\,d\ln(1-\theta))\mathbf Y\)，其中
\[
 M_0=\begin{pmatrix}0&\sigma\\0&-1\end{pmatrix},
 \qquad M_1=\begin{pmatrix}0&0\\-2+2\sigma&-1+\sigma\end{pmatrix}.
\]
在 \(t\to0,w\to0\) 的起点 \(\theta\to1\)。令 \(\gamma(q)=\Gamma(1+qb)\)。由 Gauss 联络公式，剥去奇幂后的向量是
\[
 (f,\,2g-2f)^T,\qquad
 f=\frac{\gamma(1)\gamma(\sigma-1)}
         {\gamma(1-\sigma)\gamma(2\sigma-1)},\qquad
 g=\frac{\gamma(1)\gamma(1-\sigma)}
         {\gamma(\sigma)\gamma(2-2\sigma)} .
\]
初算曾把 f 分母中的 \(2\sigma-1\) 写成其相反数，影响了奇权常数。现在[边界测试](../tests/v20backgap01_logcheck.py) 从 \(\theta=0\) 的 \((1,0)^T\) 直接用迭代积分迁移到 \(\theta=1\)，逐阶比较权 0 至 5 和 \(\sigma^0\) 至 \(\sigma^4\)，全相等。另把两腿交换，即 \(r\to1/r\)。在 \(\ln(XY)\) 的权下，奇色 S 的 G、A、C 分别有 2、4、24 个非零单项，交换后逐组相消。未用这个条件调整答案。

为同时处置移位基的表观端点极和 r 的实际 Mellin 极，额外乘
\[
 \left[(1-w)/P_0\right]^{d\sigma b}r^{e\sigma b},
 \qquad d=\pm1,\qquad e=\pm5 .
\]
原角积分中 \(w\to1\) 的两个分支幂含 \(h-j-1\) 或 \(n-1\)，没有对这一辅助因子的真实共振。r 在零、无穷的共振幂仍为整数。可直接从 \(f_m\) 看出，\(t\to0\) 对数分支的斜率由 \(m(1-\sigma)+m(\sigma-1)=0\) 决定。\(t\to1,w\to1\) 时，三个因子 \((1-t),(1-w),P_0\) 的幂之和，包括测度，只差 \(n\) 的整数平移，辅助幂一正一负相消。\(t\to1,w\to0\) 处 C 的共同斜率为 \(2-2\sigma\)，在零点非零。故固定一般 b，真实的 Mellin 奇异部是 \(A(\sigma,d\sigma)/\eta\) 型单极，\(\eta=e\sigma b\)。先平均 e 的两种符号，消去该单极和正规部分的一次 \(\eta\) 项。再平均 d 的两种符号，消去对辅助因子的一次导数。余下的 \(\sigma^1\) 就是所需有限部的导数。

[求和程序](../src/v20backgap01_logsolve.py) 对第一层 w 的端点逆矩阵检查至多一阶 \(\sigma\) 极，第二层 t 至多两阶。故保留五个连续系数即可，输入为 \(\sigma^0,\ldots,\sigma^4\)，输出为 \(\sigma^{-3},\ldots,\sigma^1\)。对明确的整数输入，提出统一 Gamma 因子后，预乘 \(b^3\) 的有理系数乘 \((1-\sigma)^3(1-2\sigma)\) 就是 \(\sigma\) 多项式级数。外泡最多一个 \(1-\sigma\) 分母，初级 Schwinger 积分最多一个 \(1-2\sigma\) 和一个 \(1-\sigma\) 分母，Gauss 的第二上标正移位还允许一个 \(1-\sigma\) 分母。第一上标最多正移一次，这一次的 \(\sigma b\) 由 \(V_*\) 的定义消去。每多取一阶 b 至多增加一次 \(\sigma\) 幂。用保守的次数界 \(j+4\) 计算 \([b^j]\) 后，程序用多一个有理点核对每列。这里的插值仅恢复已知有限次数的有理系数。

[交叉记录](../results/v20backgap01_logcheck.json) 另取 \(d=2,\ e=\pm7\) 而保留 \(\sigma^0\)。该无对数矩可以用 [原单间隔算法](../src/v20backrad_two.py) 的 \(u=1\) 与其镜像独立获得。两幂、七色的 \(b^{-3},b^{-2}\) 共 28 个系数逐项相等。检查时两条路径都未乘整体归一化和逆 Mellin 系数。

## 复算

在项目根目录将 build/lib 与 src 加到 PYTHONPATH，设置 OPENBLAS_NUM_THREADS、OMP_NUM_THREADS 为 1。输入使用已生成的 v20backrrone_01 两表，无须改写它们。

~~~powershell
python src/v20backgap01_run.py
python tests/v20backgap01_check.py
python src/v20backgap01_log.py 6
python src/v20backgap01_logrun.py 6
python tests/v20backgap01_logcheck.py
~~~

[主积分分组](../results/v20backgap01_parts.json) 的标号对应约化后的母项和调节方向，各方向只在加权平均之后具有所需的含义。[补偿分组](../results/v20backgap01_logparts.json) 另按 A、C 的辅助方向及无角分母的 G 项保存。两张结果表均为切口内部的独立分量，不能直接读作完整物理角分布的 \(\log^2(1-z)\) 系数。


## 中央间隔复用对数矩

[额外批次](../results/v20backgap01_flip.json) 接收 [中央间隔的逐项输入](../results/v20backrrone_fliplog.json)。标签和反射倍数由该批次提供。每条输入依次包含编号、A 或 C、外部 \(Z^q s^{m+h}\) 的 q 与 m、分母次数 \(i_0,j_0,n\)、能量幂 \(r^\alpha D^\beta\) 的 \(\alpha,\beta\) 及 b 多项式。共 4103 条记录，按 47 个编号保留 \(-\ln(XY)/4\) 及 \(e^{-2\gamma_E b}\)，不重复加入主表的测量因子。复算用 [v20backgap01_flip.py](../src/v20backgap01_flip.py)，结果按编号列出 \(b^{-4}\) 至 \(b^0\)，\(b^{-5}\) 在每个编号上都相消。

