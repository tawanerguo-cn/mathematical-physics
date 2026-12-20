# 双轴交叉主积分的 Laurent 边界与有限项

本节只取 [双轴角度方程](v7ward.md) 第 7 节 \(A_2 S_{La}\) 的一行，包含真实迹的行系数、CDR 归一化、干涉 2 和探测权重。它是 \(C_F C_A T_F n_f\) 的裸 PP 实项之一。没有加入其他行，不构成可观测量。这里处理正则奇点展开时的维数延拓问题。

## 1. 使角系统边界在 \(\epsilon=0\) 可用

令 \(\eta=h-1=-\epsilon\)，选择 \(\lambda=3\eta-2,\ c=2\eta,\ r=-\eta\)。第 4 节矩公式中 \(\lambda+r+2=c\)，因此
\[
 M_c(n)=\frac{1}{2\eta(3\eta-1)}
 \prod_{i=1}^n\frac{i}{i+2\eta}\ F_n,\qquad
 F_n={}_3F_2\!\left(\begin{matrix}\eta,1,2\eta\\3\eta,n+1+2\eta\end{matrix};1\right).
\]
\(n\ge1\) 时直接收敛，\(n=0\) 时用
\[
 2\eta M_c(0)=(1+\eta)M_c(1)+1/(2\eta)
\]
继续。在 \(n\to\infty\) 时 \(M_c(n)\) 是 \(n^{-2\eta}\) 乘逐整数幂的渐近级数。由 \(s\to1\) 的 \(W_c\) 表达式，在 \((1-s)^{\lambda+r+1}\) 外作有限 Taylor 展开可逐阶证明，靠近 \(s=0\) 的贡献对大 n 指数小。源块 \(M_0(n)\) 的指数是 \(1-2\eta\)。

现在看原点零阶和一阶边界的双和
\[
 T_{n,k}=\frac{(\nu)_n(g)_k}{n!k!}M_e(n)B(p+k,q+n)B(u+k,v).
\]
固定 k 的 n 尾部分和误差从 \(n^{-\alpha-k}\) 开始，\(\alpha=p+2\eta-\mathbf1_{e=0}-\nu\)。固定 n 的 k 尾从 \(k^{-\beta-n}\) 开始，\(\beta=q+v-g\)。第一式由矩的上式和 Gamma 比渐近得到，第二式同理。对实际的所有根和两阶 Taylor 系数，\(\alpha\ge1,\ \beta\ge2\) 在 \(\eta=0\) 成立。沿 n 与 k 同时大的一角，在 Beta 积分中用 \(x^{\min(n,k)}(1-x)^{\min(n,k)}\le 4^{-\min(n,k)}\) 控制。对角落另一条可能更长的边，可留出一半的 n 或 k 幂继续用一维 Beta 比控制。因此除有限个初始行里的参数极点外，在足够小的 \(\eta\) 穿孔邻域双和仍绝对收敛。按解析延拓，这些和给出物理维数附近的系统初值。

[数值延拓](../src/v7ward_laurent.py) 用两个长条求和，公共方块只计一次，忽略两指标均超过 m 的角落。对每个方向的截断阶 \(N_i=m+i\Delta\)，\(0\le i\le l\)，用权重
\[
 w_i\ \propto\ \frac{N_i^{\alpha+l-1}}{\prod_{j\ne i}(N_i-N_j)},\qquad \sum w_i=1
\]
消去前 l 个尾项，另一方向换为 \(\beta\)。复数幂用正实底的实对数。初值倒推在 \(N_l\) 处取前 \(N_l+1\) 项的 \({}_3F_2\)。以此求原点两阶边界，再用 [72 维方程](v7ward.md) 递推与输运。数值仅作截断稳定性比较。

## 2. 独立方法，先在未做能量积分的角核上展开

把 \(F_n\) 写成
\[
 1+\frac{2\eta}{3}\sum_{k\ge1} B(k,n+1+2\eta)
  \prod_{j=1}^{k-1}\left(1+\frac{2\eta^2}{j(j+3\eta)}\right).
\]
\(n\ge1\) 时，乘积在 \(\eta=0\) 的一次项为零，故 \(F_n=1+2\eta/[3(n+2\eta)]+O(\eta^3)\)。\(n=0\) 需保留二次项。对每个 k，乘积二次项是 \(2H_{k-1}^{(2)}\)，减去 \(2\zeta_2\) 后为 \(O(1/k)\)。又 \(\sum_{k\ge1} B(k,1+2\eta)=1/(2\eta)\)，所以
\[
 F_0=\frac43+\frac23\zeta_2\eta^2+O(\eta^3).
\]
先在 \(\eta>0\) 下计算。乘积收敛一致，减去其无穷乘积后，余量多一个 \(1/k\)，故该展开可亚纯延拓。这个额外常数是 t 端面延拓产生的，直接逐项设维数会漏掉。

取 \(X=1-\alpha,\ Y=X/(1-zw\alpha),\ B=1-Y,\ D=1/B\)。这里 B 只作简写。将
\[
 2\eta(3\eta-1) F_c(1)=
 2\eta(3\eta-1)\sum_{n\ge0}M_c(n)\sum_{p=0}^n
     \frac{(\eta)_p}{p!}X^pY^{n-p}
 =g_0+\eta g_1+\eta^2 g_2+O(\eta^3)
\]
按 n 求和，得到
\[
\begin{split}
 g_0={}&D+1/3,\\
 g_1={}&(2D-2/3)\ln B-D\ln\alpha,\\
 g_2={}&\frac23\zeta_2+D[2\ln^2 B+4\mathrm{Li}_2(Y)]
 -\frac43[2\mathrm{Li}_2(Y)+\tfrac12\ln^2 B]-\frac D2\ln^2\alpha\\
 &+(2D-2/3)[\mathrm{Li}_2(1-1/B)-\mathrm{Li}_2(1-\alpha/B)] .
\end{split}
\]
例如 \(n\ge1\) 的径向一次项为 \(-2H_n+2/(3n)\)，二次项为 \(2H_n^2+2H_n^{(2)}-4H_n/(3n)-4/(3n^2)\)。一次项与角一次项相乘时，令 \(G(y)=[2/(1-y)-2/3]\ln(1-y)\)。交叉和等于
\[
 \int_0^X\frac{G(Y)-G(t)}{Y-t}\,dt
 =(2D-2/3)[\mathrm{Li}_2(1-1/B)-\mathrm{Li}_2(1-\alpha/B)]-D\ln^2\alpha .
\]
上述表达式在整个开区间取实支。对紧角区的参数微分，\((1-Y)^{-1}=O(1/\alpha)\)，外面的 \(\alpha^3\) 足以控制乘对数的端面。更一般地，取足够小的复 \(\eta\) 圆，去掉显式极点后，\(F_n\) 一致有界，Pochhammer 商至多给 \(n^{O(|\eta|)}\) 的损失，角和在 \(\alpha=0\) 至多为 \(\alpha^{-1-O(|\eta|)}\)。其余端面由下式的能量权直接控制。

## 3. 有限项与全角级数

方向行的分子系数是 \(P(\epsilon)/Q(\epsilon)\)，其中
\[
 P=12-30\epsilon+12\epsilon^2+12\epsilon^3-8\epsilon^4,\qquad
 Q=24-40\epsilon+16\epsilon^2.
\]
把角因子和 [全维 CDR 归一化](cdr_phase.md) 合并，除 \(\eta^{-2}\) 和各底数幂之外的因子是
\[
 \frac34\frac{P(-\eta)}{Q(-\eta)}
 \frac{e^{-3\gamma_E\eta}\Gamma(1+\eta)^2}{(1+\eta)(1+2\eta)\Gamma(1+2\eta)\Gamma(1+3\eta)} .
\]
定义
\[
\begin{split}
 d\mu&=\frac{3z}{8}
 \frac{\alpha^3 w^3(1-w)^3}{(1-w\alpha)(1-zw)^4}\,d\alpha\,dw,\\
 L&=\ln z+3\ln(1-z)+2\ln[\alpha(1-\alpha)]+4\ln w+2\ln(1-w)
   -4\ln(1-zw)-13/6,\quad R=79/72-11\pi^2/12.
\end{split}
\]
在 \(0<z<1\)，该行的 \(\epsilon^{-2},\epsilon^{-1},\epsilon^0\) 系数依次为
\[
 \boxed{\displaystyle
 \int_{[0,1]^2}d\mu\,\left(
 g_0,\ -g_1-Lg_0,\ g_2+Lg_1+(L^2/2+R)g_0\right)} .
\]
更高负幂严格为零。这些积分系数也有不含连续积分的解析级数。令 \(\mathscr B\) 作用在
\[
 \alpha^{p-1}(1-\alpha)^{q-1}w^{u-1}(1-w)^{v-1}
 (1-w\alpha)^{-1}(1-zw)^{-t}(1-zw\alpha)^{-l}\ \mathcal D
\]
上。若 \(\mathcal D=1\)，只取 \(m=0\)，\(d_0=1,\delta=0\)。若 \(\mathcal D=\operatorname{Li}_2((zw)^\delta Y)\)，取 \(m\ge1,d_m=1/m^2,\delta\in\{0,1\}\)。替换规则是
\[
 \mathscr B=\sum_m d_m\sum_{i,j,k\ge0}
 z^{\delta m+j+k}\frac{(t)_j(l+m)_k}{j!\,k!}
 B(p+k+i,q+m)\, B(u+i+j+k+\delta m,v).
\]
对数幂对应指数参数微分，负指数要带负号。利用
\(\operatorname{Li}_2(1-1/B)=-\operatorname{Li}_2(Y)-\ln^2 B/2\) 和
\(\operatorname{Li}_2(1-\alpha/B)=-\operatorname{Li}_2(zwY)-\ln^2(B/\alpha)/2\)
把上面的全部项送入这一个级数。对于 \(|z|\le r_*<1\)，取半径 \(r_*\) 的正项二项式作界。有限个负整数移位的因子可直接展开，任意小参数移位的包络仅增加端面小幂。由于 \((1-\alpha)/(1-r_*w\alpha)\le1\)，\(m^{-2}\) 可求和。对数由参数微分产生，对应的端面仍绝对可积，故可逐项积分和微分。这给出了这一行的全角收敛级数，未将它化成有限个多重多对数。

## 4. 数值与局限

[复维数输运结果](../results/v7ward_laurent.json) 取 \(\epsilon\) 圆半径 \(1/50,1/72\)，用两组等距半格移位的 16、20 个样点，利用共轭只算上半圆。两组边界的条宽、截断步长和加速阶分别为 \((26,6,12)\)、\((38,8,17)\)，局部 Taylor 长度 76、102。九点最大相对变化按双极、单极、常数项依次为 \(1.14\,10^{-13},1.93\,10^{-13},3.21\,10^{-13}\) 以内。最高负幂的直接抽取数值约 \(4.0\,10^{-29}\) 以下。双极另将 \(\alpha\) 用
\(\int_0^1 \alpha^n/(1-w\alpha)d\alpha=[-\ln(1-w)-\sum_{i=1}^nw^i/i]/w^{n+1}\)
积分，剩余一维求积与精细组最大相对差 \(2.17\,10^{-21}\) 以内。

[先展开后积分](../src/v7ward_local.py) 直接对第 3 节的有限核作二重求积。用 \(w=(1-y)/(1-zy)\)，对 y 和 \(\alpha\) 各作 \(\sin^4 t/(\sin^4 t+\cos^4 t)\) 变换。[三组网格](../results/v7ward_local.json) 中 192 节点一组相对高精度复维数输运的 27 项最大相对差为 \(5.13\,10^{-14}\)。早先用 \(\sin^2 t\) 变换，556 节点的最大差仍有 \(1.70\,10^{-10}\)。两法共用初始传播子、角矩和迹系数，能独立检查能量积分、Laurent 展开与角度输运，不能单独检查振幅。

在 \(z=1/2\) 三个系数依次为
\(0.004333221417496144,\ 0.05457963138978038,\ 0.32310596121171053\)。
数值差用作稳定性诊断，没有作为严格余项上界。尤其单行 Laurent 系数没有在整色上实施极点消去。

~~~bash
python src/v7ward_laurent.py
python src/v7ward_local.py
python tests/v7ward_test.py
~~~
