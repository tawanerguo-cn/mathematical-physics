# 00 硬圈五边形中的相邻探测腿

按[硬圈与硬反冲的约定](v20r00.md)，第 70、71 组的圈链都是
\(N=(0,4,5,7,15)\)。第 70 组有 15 个族，第 71 组有 8 个族，额外的外部分母是 \(T_{13}=1-y\)。
这里保留 \(b=-\epsilon\) 下的原始 \(a^3\,dz\) 系数，角幂为 \(z^{n+b}\)。
两个组分别交给 00 汇总程序，尚需加入其他区域和 UV 项。

## 圈参数的一个平坦方向

写 \(x=fP,\ y=(1-f)P,\ c=1-t\)。
在角平均与 \(z\) 展开后，所有非整数幂都只涉及
\[
 H=\alpha_0+\cdots+\alpha_4,\quad
 F_0=\alpha_0\alpha_4+P\left[
   t\alpha_0(\alpha_3+f\alpha_2)+c\alpha_4(\alpha_1+(1-f)\alpha_2)\right].
\]
取 \(v=(0,-y,P,-x,0)\) 后，\(\partial_vF_0=\partial_vH=0\)。
设 \(U\) 是某项的圈参数多项式，含原始 \(\alpha^\nu\) 与 \(F-F_0\) 展开留下的整数幂。
其余圈核为 \(\Gamma(a-b)H^{2a-5-|\nu|-2b}F_0^{b-a}\)，
其中 \(\nu\) 指展开后该单项式的次数向量。

任选 \(p\in\{1,2,3\}\)。沿 \(v/v_p\) 对 \(U\) 作原函数，
令原函数在 \(\alpha_p=0\) 为零。在 \(\sum\alpha_i=1\) 的单纯形上分部后只有两个边界面。
取 \(\{p,j,k\}=\{1,2,3\}\)，对
\(\alpha_p^m\alpha_j^n\alpha_k^d\)，
[面 \(j\) 的分子](../src/v20rnags00_faces.py)为
\[
 \left(-\frac{v_j}{v_p}\right)^{n+1}
 \sum_{h=0}^d{d\choose h}
 \left(-\frac{v_k}{v_p}\right)^h
 B(m+1,n+h+1)\alpha_p^{m+n+h+1}\alpha_k^{d-h}.
\]
证明时在面 \(j\) 上沿反向线段取
\(\alpha_p\mapsto\alpha_p-s,\ \alpha_j\mapsto-sv_j/v_p,\
\alpha_k\mapsto\alpha_k-sv_k/v_p\)，积分 \(0<s<\alpha_p\)，
再乘外法向的负号及 \(v_j/v_p\)。该等式只要求原函数是多项式，
即使线段的一部分在单纯形外也成立。面上次数加一和圈链长度减一保证 \(H\) 的幂不变。

第 71 组只需未移位的角核。此时移圈向量对测量两腿的系数变化为 \((y,-x)\)，
因共线而相消，故 \(\partial_v U=0\)。
程序还能在 \(P=x+y\) 上逐一验证这个多项式恒等式。
取 \(p=1\) 时两个面可直接用
\[
  U_2=\frac{P}{y}\alpha_1 U\big|_{\alpha_2=0},
  \qquad U_3=-\frac{x}{y}\alpha_1 U\big|_{\alpha_3=0}.
\]
其链分别为 \((0,4,7,15)\)、\((0,4,5,15)\)。面上的 \(1/y\) 是新引入的，
须合并两面后才判定极点。在收敛条件不能同时满足时，先对能量幂独立调节，再按亚纯函数延拓。


## 第 70 组再去掉一个能量积分

选射影规范 \(\alpha_1+\alpha_2+\alpha_3=1\)，取
\(u=\alpha_2,\ \lambda=\alpha_3+fu\)，雅可比为一。积分范围为
\[
 0<\lambda<1,\qquad
 0<u<\min\{\lambda/f,(1-\lambda)/(1-f)\}.
\]
分为 \(f>\lambda\) 和 \(f<\lambda\) 两段。后一段同时换
\((f,\lambda,t,\alpha_0,\alpha_4)\mapsto
 (1-f,1-\lambda,1-t,\alpha_4,\alpha_0)\)，
并交换分子的 \(\alpha_1,\alpha_3\) 次数。两段共用 \(f>\lambda\) 一套积分式。
这一折叠可用于没有 \(T_{13}\) 外分母的第 70 组。

设能量部分有 \(x^{R}y^{S}\)，三个圈参数的次数为 \(m,n,d\)。
先积 \(u\)，然后对 \(f\) 从 \(\lambda\) 积到 1。
提出 \(P^{R+S+4b}\)，把后一个积分乘一次 \(b\)，得
\[
 \sum_{i=0}^{m}\sum_{j=0}^{d}
 \frac{(-1)^{i+j}}{n+i+j+1}{m\choose i}{d\choose j}
 \lambda^{d+n+i+1}(1-\lambda)^{m-i}
 I_{R-n-i,S+i+1},
\quad I_{A,B}=b\int_\lambda^1 f^{A-1+2b}(1-f)^{B-1+2b}df .
\]
这是直接展开
\((1-\lambda-(1-f)u)^m u^n(\lambda-fu)^d\)
再代入 \(u_{\max}=\lambda/f\) 的结果。[程序](../src/v20rnags00_beta.py)
也使用了 \(u\) 的次数上界。设该色未展开外分母中 \(s_{01}\) 的最大重数为 \(e\)，待取 \(z^k\)。
在 \(z=0\) 时，沿 \(u\) 改变的圈移位是零向量。
在小角展开中，它与其他外腿的点积至多从 \(z^{1/2}\) 起，其自身模平方从 \(z\) 起。
\(F-F_0\) 的一次 \(u\) 系数同样至少含半次 \(z\)，二次系数至少含一次 \(z\)。
高斯迹不依赖移圈参数。因此 \(n+i+j>2(k+e)\) 的项合并后恒为零。
这条线性截断可在求和前逐项做，须保留完整颜色和角阶的所有输入。

置 \(\Phi=[\lambda(1-\lambda)]^{2b},\ Y=2I_{0,0}\)，整数移位满足
\[
 I_{A+1,B}=\frac{(A+2b)I_{A,B}+b\lambda^A(1-\lambda)^B\Phi}{A+B+4b},
 \qquad I_{A,B+1}=I_{A,B}-I_{A+1,B}.
\]
先上移正指标，再下移负指标，使中间系数在 \(b=0\) 处正则。
对 \(X=(1-\lambda)/\lambda\) 有
\[
 d\binom{\Phi}{Y}=b\left[
 \begin{pmatrix}2&0\\2&0\end{pmatrix}d\log X+
 \begin{pmatrix}-4&0\\0&0\end{pmatrix}d\log(1+X)
 \right]\binom{\Phi}{Y}.
\]
\(X=0\) 的切向初值是 \((1,1)^T\)。此方向选择免去了在初值中处理额外 Gamma 因子。

最后取 \(x'=P(1-\lambda),y'=P\lambda,t'=1-t\)，并交换 \(\alpha_0,\alpha_4\) 的位置。
\(F_0\) 成为三角链 \((0,5,15)\) 的二次型。
把一开始固定为一的 \(\alpha_1+\alpha_2+\alpha_3\) 恢复成三角链中间变量时，
必须给它幂 \(m+n+d+2\)，以补回两维单纯形的尺度。
剩余五根正半轴用 00 的常规递推。五个轴矩、一个 \(I\) 和圈 Gamma 各抽出一次 \(b\)，
所以只需计算到第七阶。


## 共享分母的局部展开

[正半轴程序](../src/v20rnags00.py)遇到同一分母下的大量单项式时，
[局部分式程序](../src/v20rnags00_split.py)先合并分子再在根上作 Taylor 展开。
设消元变量为 \(u\)，分子为 \(\sum_{\ell=0}^D P_\ell u^\ell\)。
在根 \(A/B\) 处的 \(k\) 阶系数是
\[
 B^{k-D}\sum_{\ell=k}^D {\ell\choose k}P_\ell A^{\ell-k}B^{D-\ell}.
\]
右侧的分子用 Horner 法求。先约去共同因子，再逐个乘入其余极点的移位级数，
能避免把每个单项式分别乘上不同次幂的大公分母。
每次走这条路径都会在有理点上检查全部矩阵分量的分式和等于原值。

## 双外极点的降阶

第 70 组的 FAA 色在 \(n=0\) 时需要展开到二阶。
[角平均程序](../src/v20rnags00_parent.py)先按剩余角阶和横向点积次数合并外腿的 Taylor 系数，
使同一批项只需算一次圈导数。48,711 个输入在 \(a=1,\ldots,7\) 时分别产生
1,508、78,398、582,630、1,140,232、922,415、257,590、45,087 个单项式。
[投影程序](../src/v20rnags00_high.py)按每批至多 62,000 项累加，得到 213,797 行。

第一根正半轴记为 \(w\)。在这一轴上，\(\Phi,Y\) 两个通道的联络相同。
原点留数为零，另外两根 \(\rho_i\) 上的留数为 \(b\omega_i\mathbf 1\)，
\(\{\omega_1,\omega_2\}=\{-2,1\}\)。把共同的核记为 \(V\)，令
\(J[g]=b\int_0^\infty g(w)V(w)\,dw\)，\(J_i=J[1/(w-\rho_i)]\)。
无穷远的正则化边界值为零，所以 \(V(0)=-\sum_i\omega_i J_i\)。
对 \(m<0\) 分部积分得到
\[
 J[(w-\rho_i)^{m-1}]=-\frac{b}{m+b\omega_i}
 \left[(-\rho_i)^m V(0)+
 \sum_{j\ne i}\omega_j J\left[\frac{(w-\rho_i)^m}{w-\rho_j}\right]\right].
\]
右侧分式的最高极点次数严格降低。[首轴程序](../src/v20rnags00_first.py)
按极点次数从高到低累加剩余四轴的多项式系数。每次约掉能整除分子的公因子，
最后同时代入两个 \(J_i\) 的基变换。初始单项式的三根幂 \(d_0,d_1,d_2\)
逐项满足 \(d_0\geq 0,\ d_0+d_1+d_2<0\)，故只需在两个非零根处作局部 Taylor 展开。
通分时把带有同一因子的项先相加再乘入该因子，可以减少展开多项式的次数。

到第二轴时，联络变成了 \(4\times 4\) 矩阵。设 \(Z\) 是一项的行向量系数，
\(M_i\) 是去掉 \(b\) 后的根留数，则分部积分对这一行的作用是
\[
 G=bZ(m\,\mathbf 1+bM_i)^{-1}
   =\frac{b}{m}\sum_{\ell=0}^{4} Z\left(-\frac{bM_i}{m}\right)^\ell
    \pmod{b^6}.
\]
对无穷远的多项式部分，\(M_i\) 换成所有根的留数之和。
[矩阵递推程序](../src/v20rnags00_second.py)把 \(G\) 的分量存成后三轴与 \(b\) 的多项式，
先对同一根同一阶的系数通分，再计算与其他根的混合项 \(-G M_j\)。
由此只需暂存各阶的分子和因子幂。原点和无穷远处的边界级数沿用正半轴程序。

## 验证范围

[独立核验](../tests/v20rnags00_check.py)把平坦方向的两面公式与原始单纯形的
\((\alpha_3+f\alpha_2)^k\) 矩作比较，共 8,580 项有理恒等式。
另对 450 组 \(I_{A,B}\) 与直接不完全 Beta 函数比，对 336 组 \((f,u)\) 二重积分与
Gauss–Jacobi、Gauss–Legendre 公式比。后一项最大相对差为 \(1.92\times10^{-14}\) 以内。
把原始圈分子取为 1、\(a=3\)，保留 \((xy)^2\) 的能量权，七轴原式和五轴公式都得到
\[
 -\frac{1}{18b^3}+\frac{16}{27b^2}
 +\frac1b\left(-\frac{2561}{648}+\frac{35\pi^2}{216}\right)
 +\frac{30845}{1296}-\frac{5\pi^2}{3}-\frac{65\zeta(3)}{18}+O(b).
\]
[验证数据](../results/v20rnags00_check.json)记录了这几项结果。

另将计算中改变运算顺序的环节单独交叉核对。

* 用 FAf 的 10 个输入及 FAA 的 65 个双外极点输入，分两种次序展开圈与外腿，
  代入 \(P=x+y,\ c=1-t\) 及第三能量 \(1-x-y\) 后，
  [8 个圈幂的分子差](../results/v20rnags00_parent_check.json)均恒等于零。
* 将 FAf 的全部 2,171 个输入及 FAA 的 60 个双外极点输入分别作两种三角链投影。
  在两个有理点上[核对 64 个系数](../results/v20rnags00_form_check.json)，差均为零。
* 取 8 种分母幂，比较首轴标量递推与通用矩阵程序，在三个有理点
  [核对 72 个系数](../results/v20rnags00_first_check.json)，差均为零。
  对 FAA 的 213,797 行完整输入，另将 117 种首轴幂次分别代入通用矩阵递推，
  在同一个有理点比较两种算法的 28 个输出分量，全部相符。首轴消元后有 151,223 行。
* 第二轴的比较同时包含原点高阶极、非零根和无穷远多项式项。6 个测试输入经两种
  递推后，在三个有理点[核对 216 个系数](../results/v20rnags00_second_check.json)，差均为零。
  FAA 实际输入的第二轴分式分解共有 20 种根和阶数组合、83,214 行。
  在一个有理点检查分解前后的 24 个分量，再用通用矩阵递推逐个核对分部后的 72 个分量，
  两次均完全相符。随后三轴、两轴和单轴的输入分别只有 7,963、488 和 25 行。

这些核验覆盖了求和中使用的关键恒等式。直接七轴积分的逐阶比较只针对上面的标量例子。


## 运行方式

在项目根目录下运行以下命令。分色、分角阶与各轴检查点保存在
`build/v20rnags00/`，从原输入生成的原始缓存保存在
`build/v20rmv_00/`。两处都允许从空目录开始。
检查点只应用于相同的输入和求解程序。各 Python 入口单进程运行，使用本机 930 MiB 内存限制。
下面分进程顺序执行，在第 70 组 FAA 的首轴完成后释放多项式分配器保留的内存。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
python src/v20rnags00.py 71
python src/v20rnags00.py 70 --limit -1
python src/v20rnags00.py 70 --cols 0 1 4
python src/v20rnags00_high.py prepare
python src/v20rnags00_high.py first
python src/v20rnags00_high.py run sum
python tests/v20rnags00_check.py
python src/v20rnags00_high.py check
python tests/v20rnags00_form_check.py
python tests/v20rnags00_first_check.py
python tests/v20rnags00_second_check.py
~~~

## 两组结果

[第 70 组](../results/v20rmv_00_70_0.json)从 117,890 个原始输入得到 27 个非零系数，
其中 \(n=-1\) 有 11 个，\(n=0\) 有 16 个。FAA 的 \(n=-2\) 和 FAf 的 \(n=-1\)
各阶均为零。下表列出三重极的系数，两个角阶都没有更高极点。

| 颜色 | \(n=-1\) | \(n=0\) |
| --- | ---: | ---: |
| FFF | \(0\) | \(-893/7200\) |
| FFA | \(-1/72\) | \(-353/14400\) |
| FAA | \(-143/23040\) | \(26797/806400\) |
| FAf | \(0\) | \(13/2520\) |

完整表中的[角负幂](../results/v20rmv_00_70_-1.json)和
[除 FAA 外的各色](../results/v20rnags00_nonFAA.json)均已与先行的部分表逐行比较。
这两张部分表仅供交叉核对，汇总时只取完整表一次。

[第 71 组的 15 个系数](../results/v20rmv_00_71_0.json)全部位于 \(n=0\)。
原始输入共 44,595 个。
FFF、FFA、FAA 的两个面各有四重极，依次为
\((-1/24,1/24)\)、\((1/16,-1/16)\)、\((-1/48,1/48)\)，
相加只剩三重极及以下各阶。S 的三重极也相消，二重极为
\(-3\zeta(3)/2-91/360+5\pi^2/24\)。

