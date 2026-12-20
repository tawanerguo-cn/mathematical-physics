# 背对背端裸 RV 的首幂、次幂与最高对数

取 \(b=-\epsilon,\ y=1-z,\ \xi=y/z\)，\(H=z^3E\)。四体一圈干涉按 \(a^3\) 计，\(a=\alpha_s(Q)/(2\pi)\)，Born 分母，开角 \(dz\) 密度。这里的 RV 不含耦合反项。颜色顺序是 \(F^3,F^2N,FN^2,F^2f,FNf,Ff^2,\kappa\)，其中 \(F=C_F,\ N=C_A,\ f=T_F n_f\)。

[主表](../results/v20backrv_join.json)的两个 projection 分别来自两次独立的辅助指数移位。二者在每个积分族内相同。令 \(L=\log\xi\)，各表的 log 或 log_raw 行 \([c,m,j,q]\) 表示
\[
 q\,\xi^{n+mb} b^{j-h} L^j .
\]
主表为 \(n=0,h=5\)，[首幂第一层](../results/v20backrv_lead.json)为 \(n=-1,h=5\)，[首幂第二层](../results/v20backrv_next.json)为 \(n=-1,h=4\)。没有列出的项在相应层为零。

## 结果

在主表中仅前三色非零。下列每个括号按 \(1,bL,(bL)^2\) 升幂排列，另乘 \(b^{-5}\xi^{mb}\)。

|色| \(m=1\) | \(m=2\) | \(m=3\) |
|---|---:|---:|---:|
|\(F^3\)|\(-189/4\)|\(36,-30,6\)|\(45/4,-33/2,9/2\)|
|\(F^2N\)|\(93/8\)|\(-6,21,-6\)|\(-45/8,39/4,-15/4\)|
|\(FN^2\)|\(69/8\)|\(-6,3,0\)|\(-21/8,12,-15/4\)|

从 \(H\) 转回 \(E\) 时，\(\xi^{n+mb}z^{-3}=y^{n+mb}(1-y)^{-3-n-mb}\)。首幂传入 \(y^0\) 的最高对数系数为 2 倍，来自 \(mb\) 或 \(\log z\) 的位移都降低对数次数。更小整数幂 \(n=-2,-3\) 也单独作了[同层计算](../results/v20backrv_lower.json)，各只剩 19 和 1 个非空六维初形，合计分别为零。原法扇的整数下界是 \(-3\)。因此裸 RV 的有限项有
\[
 [y^0\log^5 y]\,E_{\rm RV}
 =\left(-\frac{1247}{60},\frac{403}{240},\frac{871}{32},0,0,0,0\right).
\]
[逐阶检查表](../results/v20backrv_check.json)列出全部 \(k=0,\ldots,5\) 的 \(b^{k-5}\log^k\) 项，还列出首幂的 \(b^{k-4}\log^k\) 项。单独的裸切口中要区别 \([b^0\delta^{-6}]M\) 与 \([b^0\delta^{-5}](b+\delta)M\)，后者另有 \([b^{-1}\delta^{-5}]M\)。主表的 direct_b0 和 lambda_b0 分别记录这两项，后二者在全部切口的负幂相消后才会相同。

## 共同极点的提取

沿用[角矩](v20mellin.md)与[背对背法扇](v20backfan.md)。设 \(\alpha=2+n-\delta\)，则
\[
 M=\int_0^\infty \xi^{\delta-n} H\,d\log\xi,\qquad
 \lambda=-n+b+\delta .
\]
每根原始极射线的分母是 \(p+nw+Sb-w\delta\)，整数 \(p\ge L_{\min}\)，指数表中的 \(S\) 已减掉一次 \(w\)。只有 \(w<0\) 的移动极点给出 \(m>1\)。对于一般 \(b\)，正向 \(w>0\) 的锥在[角卷积](v20backfan.md)中只在内角变量小于 1 的部分出现，展开 \(1/r\) 给 \(m=1\) 的 Taylor 支。正向松下界 \(L_{\min}=0\) 的 50 条射线用实际圈分子[复筛](../results/v20backrv_forward.json)后仍有 41 条为零下界。这里直接分离逆变换中的两段，因此无需把这些正向候选当作负向移动根。

对 \(n=0\)，先取 \(\lambda M\) 的 \(t^{-5}\) 项，\(b=tB,\delta=tD\)，并只保留随 \(D\) 有极点的有理部分。每根负向射线给出 \((D+mB)^{-1}\) 或更高重数。主表 shifted 的 \([c,m,j,v]\) 表示 \(v B^{j-5}(D+mB)^{-j}\)。由 \(\lambda B(\lambda,3+4b)=1+O(t)\) 和 \(G_{\rm RV}(0)=1\)，最高层无额外归一因子。除回 \(B+D\) 即得 raw。可能遗漏的 \(D\) 无关常数乘 \(B^{-5}\) 仅改变 \(m=1\) 的单根。在 Laurent 展开中该常数恰是 \(H\) 的 \(b^{-5}\) 项。由[裸 RV 固定角极点](v20hardpole.md)，开角从 \(b^{-4}\) 开始，故总色投影中该常数为零。这个条件只用于单根，所有 \(m>1\) 的留数均从原始圈源求出。对更高齐次层同理。[收敛盘](v20backfan.md)允许逐阶比较整数幂与对数幂。

以下解释为何只需五维真面及其余环积分。每个拉取单纯锥端点先沿所有奇异轴作有限 Taylor 减法。齐次项局部形如
\[
 \frac{P_{r-5}(B,D,u)}{\prod_{i=1}^r\ell_i(B,D,u)},\qquad
 \ell_i=S_iB-w_iD+v_i u.
\]
\(u\) 是附加的单项式指数，分子是次数 \(r-5\) 的齐次多项式。取包括角坐标的五维一般线性子空间，令其余四个方向由同一族共用。固定 \(B\) 及原参数，令这五个移动坐标为未知量。对 \(D\) 的每个移动极点先取一元部分分式。临时把交点分开后，在该超平面上余下 \(r-1\) 个线性分母，用四维插值分成每项四个分母。其理由是，余下任选四个分母的公共零点处，只有该四元组对应的乘积基函数非零；这样的基函数数为 \(\binom{r-1}4\)，正好等于四变量次数不超过 \(r-5\) 的多项式维数。退化时先用一般位移，求和后取极限。这样就无需假设纯水平面秩小于五。对首幂第一层将五改成六。

归并所属单纯锥时，五个轴若不构成原法扇真面，法向初形在余环还具有连续缩放对称性，带任意单项式指数的全正轴纯幂积分亚纯延拓为零。真面 \(F\) 上则得到原初形沿剩余正实环的完整积分。[投影与权重](../src/v20backweight.py)取满足 \(V_F g=-S_F\) 的移位 \(g\)，在下式中 \(C\) 是保留的原列，
\[
 W_F=\sum_{\sigma\subset F}\frac{\left|\det V_{\sigma,\overline C}\right|}
                 {\prod_{i\in\sigma}(S_iB-w_iD)} .
\]
余环上单项式斜率变为 \([j<2]+g_j\)，五个多项式 \(R,Y,D_{\rm poly},K,H_{\rm loop}\) 的指数斜率为 \((-3,-4,1,-2,-2)\)。若有较高维共极点，取投影后的余环积分的常数项，不能先在积分前令 \(b=0\)。


## 原始圈源与余环积分

在 1016 族中，[筛选程序](../src/v20backrv_faces.py)找到 754 族含至少一个负向移动轴，且有维数至少五的候选面。对每个源导数多重指标 \(a\)，以最小加法递推求所有轴及轴和方向上的最低次。一次 D 或 K 导数的代价等于相应源多项式的最低次减去零源多项式的最低次。保留每个面上所有轴都可能取零幂的项。下面两列计数分别在几何筛选后、圈源筛选后取得。

|维数|候选面|有合格源的面|常数项仍非零的面|
|---:|---:|---:|---:|
|8|4|1|0|
|7|330|152|36|
|6|5458|3731|1060|
|5|22287|15757|见下文|

表中常数项指余环积分前有理函数分子的 \(b^0\)。七维的 36 个非零初形只余三维单纯形 Dirichlet 积分，用[独立变量替换](../src/v20backrv_beta.py)逐面逐色均得零。七维另有 12 幅自 \(b^1\) 开始，六维另有 283 幅自 \(b^1\) 开始。对七维全部 48 幅及六维全部 1343 幅作余环积分并保留高面传入的极点修正，每一幅的投影常数项均为零。

[常数项递推](../src/v20backrv_jet.py)在 RR 算法上加入圈分子。对 loop_terms 的条目 \((c,j,a,v,h,w)\)，基本指数向量的圈部分加 \(v\)，\(H_{\rm loop}\) 的指数减 \(h\)，初始标量乘
\[
 w\,b^j\,(-1)^{|a|}\prod_i a_i! \Big/\prod_I(d_I-1)! .
\]
对任一源取非零分量 \(a_l\)，每步取一个源指数 \(u\) 并乘 \(u_l/a_l\)，再乘被导多项式的当前幂，降低该幂一次。源用尽后依同一 Euler 算子递推法向 Taylor 次数，用每个待提取方向的剩余次数约束截断。每个源的显式 \(b\) 最高保留到能容纳它的最大共同面维数减目标阶。这样不会遗漏 \(b\cdot b^{-1}\) 项。若法向已满足零次要求，直接保留初形在余环上的有理函数。面较大时采用[伴随递推](../src/v20backrv_adjoint.py)，先合并同一目标次数和剩余导数的系数，再沿降阶边推送。第一批 280 个目标面经两算法得到逐字相同的 104 条非空记录。

五维结果包括由高维面支撑的含 \(b\) 分子，合计 8422 个非空初形。8267 个用[两层 Beta 递推](../src/v20backrv_int.py)直接积完。若沿一个本原方向只有一个多项式有两层 \(U+q^w V\)，径向积分为
\[
 \int q^{A}(U+q^w V)^P\,d\log q
 =\frac1w B(A/w,-P-A/w)U^{P+A/w}V^{-A/w}.
\]
计算中检验所有整数幂所对应的 Beta 参数平移均为整数。沿同一面所用的 Gamma 斜率与分子项无关。将 \(\Gamma(k+sb)\) 统一移至 \(\Gamma(1+sb)\)，把有理升降阶的 Laurent 系数先按面、色合并。Beta 的共同正规因子是 \(1+O(b^2)\)，单项虽有 59343 个二极，合并后在每个面、色和投影上都没有负次，故这个共同因子不改变所取常数项。

其余 155 幅在[降维程序](../src/v20backrv_extra.py)中化为两个正坐标 \(X,Y\) 的五个因子 \(X,Y,1+X,1+Y,1+X+Y\)，用[二维正则积分](v20backexc.md)的对数连接求值。部分径向宽度为 2。另有第 943 族的四幅需要先作加性变换。按初形保留的五个坐标记为 \(a,v,c,d,e\)，则
\[
 D=1+a+e,\qquad K=D[1+v(c+d)+c]+(a+e)d .
\]
若 \(H_{\rm loop}=d\)，把它的幂并入 d。以 \(A,V,C,T,E,p,q\) 分别表示 \(a,v,c,d,e,D,K\) 的右上幂。先用 \(a+e=u\)，积掉比值，再积 v，继而用 \(d=Yc\) 积 c。令 \(s=C+T-V,\ h=p+q+s,\ X=1/u\)。得到三项
\[
 B(A,E)\,B(V,-V-q)\,B(s,-s-q-V)
\]
和五因子的指数向量
\[
 (s-A-E-h,\ T,\ h,\ -V,\ -s).
\]
这是正变量之间的精确等式，最终的所有投影值为有理数。在 4549 幅至少一组移位给出非零值的面中有 4410 幅单面结果发生变化，乘法锥权后每族差异消失。

## 首幂和复核

以 \(n=-1\) 改变目标次数，条件从 \(L_{\min}\le0\) 变为 \(L_{\min}-w\le0\)，是现有负向候选的子集。首幂无需除 \(\lambda\)，公共因子为
\[
 G_{\rm RV}(b)B(1+b+\delta,3+4b)
 =\tfrac13[1-(43b+11\delta)/6]+O(t^2).
\]
[首层程序](../src/v20backrv_lead.py)的 609 个六维和 32 个七维非空初形全部可用 Beta 积分。七维均为零，六维有 426 个非零余积分。[次层程序](../src/v20backrv_next.py)的 3612 个非空初形含 135 个二维母积分，余环积分的单极重建首层，与六维直接计算的六个非零系数和所有零项相等。另检查 251 个没有本层源、只可能由高维面支撑的五维面，20 个含 \(b\) 的分子在余积分后均不贡献。首层及更低整数幂的相同补充检查没有新增的面。

[核对脚本](../tests/v20backrv_check.py)不以全角极点反解这些系数。首幂和次幂共有 42 个可与[固定角前两极](v20hardpole.md)的初等表达直接核对的项，完整的[四极表](v20backpole.md)提供 84 个对照项，两个检验都逐项相等。单射线法独立给出了 [\(m=4\)](v20backm4.md)、[\(m=5\)](v20backm5.md)、[\(m=6,7\)](v20backm67.md) 的结果。按族、色和斜率检查，非零项共 \(179+80+29+79=367\) 条，及其余全部零项都一致。

## 复算

从交付的筛后积分表直接复核可运行以下命令。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python tests/v20backrv_check.py
python tests/v20backrv_orphan.py
python -c "from v20backrv_next import combine_next; combine_next([0,700,840,1016],True)"
~~~

从源表重建各层可依次运行以下命令。分片端点按左闭右开理解。大分片由伴随递推产生，700 至 708 用直接递推。finish 复用已存在的完整积分表，要强制重建某一片可用 int 与 extra 两个入口。

~~~powershell
python src/v20backrv_faces.py faces
python src/v20backrv_faces.py
python src/v20backrv_forward.py
python src/v20backrv_jet.py 0 1016 7 8
python src/v20backrv_jet.py 0 1016 6 6
python src/v20backrv_beta.py
python src/v20backrv_int.py 7 8
python src/v20backrv_int.py 6 6
python src/v20backrv_five.py
python src/v20backrv_finish.py 0 170 300 430 630 700 708 721 840 870 910 950
python src/v20backrv_join.py
python src/v20backrv_lead.py
python src/v20backrv_lower.py
python src/v20backrv_next.py 0 700
python src/v20backrv_next.py 700 840
python src/v20backrv_next.py 840 1016
python src/v20backrv_next.py combine 0 700 840 1016
python src/v20backrv_orphan.py
python src/v20backrv_orphan.py -1 6
python src/v20backrv_orphan.py -2 6
python src/v20backrv_orphan.py -3 6
~~~

