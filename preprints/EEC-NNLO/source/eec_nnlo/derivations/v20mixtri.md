# 混合调节下单个夸克端的 \(q\to qgg\) 非 Abelian 实三共线积分

原始 \(q\bar q ggg\) 迹中取 \(C_F^2 C_A\)，剥去硬三体树。保留一个夸克端，含两个簇内胶子的 \(1/2!\) 和外部径向积分 \(1/(2\nu)\)。不含同味交换及 \(S,D,O\) 投影。[精确结果](../results/v20mixtri.json) 为
\[
\begin{aligned}
 \mathcal T_q^{NA}(\nu)
 &=\frac{1}{2\nu^4}-\frac{5}{3\nu^3}
   +\frac{1}{\nu^2}\left(\frac{269}{72}+\frac{\pi^2}{12}\right)\\
 &\quad+\frac{1}{\nu}\left(-\frac{1735}{216}-\frac{5\pi^2}{18}+\frac{11}{4}\zeta(3)\right)
   +\frac{22195}{1296}+\frac{287\pi^2}{432}+\frac{\zeta(3)}{24}-\frac{11\pi^4}{90}
   +O(\nu).
\end{aligned}
\]
常数项约为 \(11.82719169932297053\)。这里只在四维取真实三共线核，全文用 \(\beta=\nu/2\)。代码中的 b 就是 \(\beta\)。

## 1　标号、尺度和三条角边

令 \(x,y,z\) 为夸克和两个胶子的光锥分数，\(x+y+z=1\)。记 \(\tau_{mn}\) 为横向角距平方，
\[
 a=xy\tau_{qi},\qquad b'=xz\tau_{qj},\qquad c=yz\tau_{ij},\qquad M=a+b'+c.
\]
[生成器](../src/v20mixtri_kernel.py) 对原始夸克、反夸克位置固定为新槽位 0、3，余下三个胶子在 1、2、4 上取六排列再除以 2。 用 [三共线齐次提取](v9triple.md) 后，硬树为 \([2H(H+J+K)+J^2+K^2]/(JK)\)。除去它，保留的核满足
\[
 P_{qgg}^{NA}=\frac{-N(a,b',c,x,y)}{2a b' c^2 M^2 yz(1-x)^2},
 \qquad N=\sum w_{jklde}a^j(b')^k c^l x^d y^e,\qquad j+k+l=4 .
\]
[177 项的精确核](../results/v20mixtri_kernel.json) 与两条胶子互换对称。同一处理下 \(FFF\) 色的结果和 [Abelian 分支](v20puretri.md) 交叉相乘后相同。

令 \(\tau_{ij}=1,\ \tau_{qi}=|1+t|^2,\ \tau_{qj}=|t|^2\)，则
\[
 \mathcal T_q^{NA}=\frac{1}{2\nu}\int_{x+y+z=1} dx\,dy\,xyz
 \int_{\mathbb C}\frac{d^2t}{\pi}
 P_{qgg}^{NA}\left(\frac{y^2z^2 |t||1+t|}{M^2}\right)^\nu .
\]
沿整体角尺度 \(r\) 积分至 \(r M=1\) 给出 \(M^{-2\nu}/(2\nu)\)。在分子每行中把三边都除以 \(M\)，非整数幂改写为
\[
 (yz/x^2)^\beta\left(\frac{a}{M}\right)^\beta
 \left(\frac{b'}M\right)^\beta\left(\frac{c}{M}\right)^{2\beta}.
\]
剩余的角测度是 \(xyz\,d^2t/(\pi M^2)\)。

## 2　行列式和有限区间上的两个参数

在上式测度中考察三个归一化边的幂矩 \(I(A,B,C)\)。以两个独立复变量 \(p,q\) 代替 \(1+t,t\) 后，\(a=xy|p|^2,\ b'=xz|q|^2,\ c=yz|p-q|^2\)。取 \(p=\lambda(1+t),q=\lambda t\) 积掉公共复尺度，得到
\[
 I(A,B,C)=\frac{xyz}{\Gamma(2+A+B+C)}
 \int\frac{d^2p\,d^2q}{\pi^2}a^A(b')^Bc^C e^{-(a+b'+c)} .
\]
对三条边加 Schwinger 参数 \(P,Q,R\)。行列式除以 \(xyz\) 后为
\[
 (1+P)(1+Q)(1+R)
 \left(\frac{z}{1+P}+\frac{y}{1+Q}+\frac{x}{1+R}\right).
\]
三个分母已经包含相应的光锥分数。取 \(u=z/(1+P),\ v=y/(1+Q)\)，将第三个参数先作 Beta 积分，得到
\[
\begin{aligned}
 I(A,B,C)
 &=\frac{\Gamma(1+C)}{\Gamma(-A)\Gamma(-B)\Gamma(2+A+B+C)}
   \int_0^zdu\int_0^ydv\\
 &\quad\times
   \frac{u^A v^B}{(z-u)^{1+A}(y-v)^{1+B}}
   \frac{(u+v)^C}{(x+u+v)^{1+C}} .
\end{aligned}
\tag{1}
\]
先取 \(-1<\Re A,\Re B,\Re C<0,\ \Re(A+B+C)>-2\)，再作解析延拓。若单项式单独不收敛，可以在原始求和前对各个角面和能量分数赋一般幂。相同因子带相同附加幂，合并后再解除，避免分拆 \(c^{-2}\) 项时改变极限。

## 3　逐行系数和四个 Euler 积分

[程序](../src/v20mixtri.py) 令
\[
 A=j-1+\beta,\quad B=k-1+\beta,\quad C=l-2+2\beta,
 \qquad Y=y/x,\quad Z=z/x,\quad S=1+Y+Z,\quad (U,V)=(u,v)/x .
\]
附加 \(x^{\delta\beta}\) 来分开单项式的端点共振。每行的常数为
\[
 -\frac{w_{jklde}}{8\beta}
 \frac{\Gamma(l-1+2\beta)}
 {\Gamma(1-j-\beta)\Gamma(1-k-\beta)\Gamma(2+4\beta)} .
\]
积分域为 \(Y,Z>0,\ 0<U<Z,\ 0<V<Y\)。下式乘 \(dU\,dV\,dY\,dZ\) 后即为剩余积分。
\[
 \frac{Y^{e-1}S^{2-d-e}}{Z(Y+Z)^2}
 \frac{U^{j-1}V^{k-1}(U+V)^{l-2}(1+U+V)^{1-l}}
 {(Z-U)^j(Y-V)^k}
 \left(\frac{YZ}{S^\delta}\frac{UV}{(Z-U)(Y-V)}
 \frac{(U+V)^2}{(1+U+V)^2}\right)^\beta .
\tag{2}
\]
这里 \(YZ\) 的幂直接来自 \(yz/x^2\)，没有额外乘 \((xy)^A(xz)^B(yz)^C\)。

每轴保留规范积分 \(W_r=\beta\int d\xi\,F(\xi)/(\xi-r)\)，再用 [Euler 分部](../src/v20rvjet_euler.py) 把全部整数移位移到规范基。各层字母如下。
\[
\begin{array}{c|l}
 U&0,Z,-V,-1-V\\
 V&0,Y,-1,-Z,-1-Z\\
 Y&0,-1,-Z,-1-Z\\
 Z&0,-1,1
\end{array}
\]

维数依次为 \(1,3,6,13\)。\(Y=-Z\) 处必须保留有理权新增的行。末端的 1 是变动字母重合产生的表观奇点，按正轴两侧同一切向常数连接。

在 \(V\lesssim Y\ll Z\ll1\) 的起始区，记
\(g(a,b)=\Gamma(1+a\beta)\Gamma(1+b\beta)/\Gamma(1+(a+b)\beta)\)。
\(U\) 的四个分量按上表顺序，在 \(U\sim Z\) 和 \(U\sim V\) 分别给
\[
 g(3,-1)(1/3,1,1/3,0),\qquad
 g(1,-3)(2/3,0,-1/3,0).
\]
第二个区域带 \(V^{3\beta}\)，因此下层对 \(r=1,4\) 分别乘
\(g(r,-1)(1/r,1,0,0,0)\)。这些矩由对有限区间或正半轴的 Beta 积分得到。其余 \(Y\) 的两个尺度为 \(Y\sim Z\) 和 \(Y\sim1\)，用 [切向输运](../src/v20jpent_seed.py) 后只需 0、1、负 1 的迭代积分。

## 4　为何可以精确解除辅助幂

由原始实三共线积分检查端点。按三条腿中能量最大者作射影规范。胶子最大时用 \(x:y:z=r:1:s\)，另一胶子的情形由对称性给出。夸克最大时用 \(1:r:s\)，总有 \(0<r,s\le1\)。在复射影角面上，把相距最近的一对放在角距平方 \(q^2\)，另两边为 \(1,\ 1+q^2-2q\cos\phi\)。三条很近的情形已由总尺度积分处理，因此所选的另两条边有正下界。

令三条角距平方为 \(\alpha_1,\alpha_2,\alpha_3\)，依次对应 \(qi,qj,ij\)。去掉光锥分数的公共分母后，在胶子最大图和夸克最大图分别取
\[
 (a,b',c)\propto(r\alpha_1,rs\alpha_2,s\alpha_3),
 \quad (r\alpha_1,s\alpha_2,rs\alpha_3).
\]
记右侧三数之和为 \(W\)。将 \(N\) 同步代入并清除 \(1+r+s\) 的分母，所得多项式为 \(\widehat N\)。在对数测度下，胶子最大图的绝对值估计只需保留
\[
 \frac{q^2|\widehat N|}{s^2\alpha_1\alpha_2\alpha_3^2 W^2}
 \left(\frac{s^2\alpha_3\sqrt{\alpha_1\alpha_2}}{W^2}\right)^\nu r^{\delta\beta} .
\]
夸克最大图再乘 \(r^{-2}(r+s)^{-2}r^{2\nu}\)，并去掉 \(r^{\delta\beta}\)。正多项式 \(W\) 只会给出 \(r\sim s,\ rq^2\sim s,\ r\sim sq^2\) 中的一条分界。加上 \(r+s\) 的分界后，三轴的估值射线均在
\[
  (1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,2,1),(2,0,1)
\]
之中。末两条按具体角图选取。[多项式核验](../tests/v20mixtri_bound.py) 显示全部面整数幂非负。整数幂为零的轴一律带 \(2\nu\)，而 \(x\to0\) 的每条轴整数幂至少为 1。

因此端点减去常数后，\(x\) 的任意对数幂均不提高极点阶数。三条角能量轴和整体尺度给的最高阶是四。由 \(x^{\delta\beta}\) 的指数展开，\([\nu^{j-4}]\mathcal T(\nu,\delta)\) 必为 \(\delta\) 的至多 \(j\) 次多项式。程序在 \(\delta=3,\ldots,9\) 算出精确表达式，每阶用前 \(j+1\) 个值唯一确定多项式，剩余的值逐项检验，再取 \(\delta=0\)。

## 5　交叉检验

[另一种次序](../src/v20mixtri_other.py) 在高斯行列式中先积 \(P\)，保留对应 \(c\) 的参数。此时 \(U\) 区间变为 \((0,1)\)，起始尺度为 \(1,Z,V\) 三种。对此前未使用的 \(\delta=10,\ldots,14\) 复算，从 \(\nu^{-4}\) 到 \(\nu^0\) 的 [25 个等式](../results/v20mixtri_other.json) 全部成立。

[直接角积分](../tests/v20mixtri_numeric.py) 对区域 \(|t|\le |1+t|\) 取半平面极坐标并对换两腿补足另一半，以独立的两参数正方形求积检验式 (1)。三组能量分数、三组非整数矩共 [九次比较](../results/v20mixtri_numeric.json) 的最大相对差为 \(6.36\times10^{-14}\) 以内。这是角矩检验，完整 Laurent 系数由上文解析分部求出。

从项目目录运行

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20mixtri_kernel.py
python tests/v20mixtri_bound.py
python src/v20mixtri.py
python src/v20mixtri_other.py
python tests/v20mixtri_numeric.py
```
