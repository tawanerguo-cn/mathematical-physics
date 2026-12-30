# FFf 半角的全质量求和

这里 \(z=(1-\cos\chi)/2=1/2\)，对应探测器夹角 \(\chi=\pi/2\)。截面按 Born 归一，展开量 \(\alpha_s(Q)/(2\pi)\)，密度按单位 z。取非单态 \(C_F^2 T_F n_f\) 的系数。沿用[原有 CDR 谱匹配](primary_match.md)和[局部减法](primary_sub.md)。整色装配仍用[全角公式第一节](v20ab_closure.md)。本页给出五体余项的独立解析求和，处理 36 个初级对、134 个混合对和 40 个次级对积分区。

**半角结果为 \(C_{FFf}(1/2)\simeq-6.905803\)。** [装配表](../results/v20ab_half.json)保存额外数位，便于定位各项误差。两组部分共享坐标图的求和给出 \(-6.90580263595\) 和 \(-6.90580267658\)，相差 \(4.06\times10^{-8}\)。这个差只反映数值收敛情况，目前没有严格误差界。原先低阶定质量方案给出的 \(-6.90925\) 留作比较，未参与新结果的组装。

| 五体球面余项 | \(\nu^{-3}\) | \(\nu^{-2}\) | \(\nu^{-1}\) | 常数项 |
|---|---:|---:|---:|---:|
| PP、PG、GP | 4.219754664419 | −13.457022252815 | 26.439772948241 | −42.01491033650 |
| PS 含胶子 | 约 0 | 3.444855704078 | −18.047618391951 | 51.50676398481 |
| SS 两半区合并 | 0 | 0 | 0 | −0.12123545805 |
| 合计 | 4.219754664419 | −10.012166548736 | 8.392154556291 | 9.37061819026 |

其它已匹配的块共 \(-16.27642082622\)。五体余项的负次幂独立对应旧零质量谱多项式减去软、共线及接触转移，三个差依次为 \(-4.35\times10^{-14}, 1.65\times10^{-13}, 3.49\times10^{-12}\)。未从这三个目标值反推任何级数系数。

## 一项必要的改正

[旧图册](v20ab_closure.md)把实图 SS 的初级极角也按四体干涉的交换对称性折半。这个操作对五体的单腿映射不成立。即使角分布只测量次级对，所用球面减项也选定了初级腿。交换两初级腿保持积分，通常改变映射后的被积函数。用 \(r=(1-\cos\theta_1^*)/2\) 表示极角，应保留全区间 \(0<r<1\)。旧的角度求积已覆盖两半，新级数也要各算一次。次级两条被测腿的交换仍成立。旧图册的 2066 个积分区中，SS 只描述了低 r 半区的两倍。

实际两个半区分别贡献 \(-0.00361463535\) 和 \(-0.11762082269\)。这个改正适用于全部开角。一般 z 取 \(p=(1-z)X/(1-zX)\)，有 \(X=p/(1-z+zp),\ Y=1-p,\ \gamma=zp(1-p)/(1-z+zp)\)，且 \(0<p<\sqrt{1-z}/(1+\sqrt{1-z})\)。在相同的 \(t,r,\gamma,\lambda\) 上，令 \(Q_\parallel\) 为纯纵向自旋投影，\(Q_{1/2}\) 为本页使用的投影。这里 \(Q_{1/2}\) 指把横向权设为 \(2u/[(a+b)^2-4u]\)，其余运动学按当前 z 计算。任意 z 的张量收缩就是
\[
 Q_z=Q_\parallel+\frac{1-z}{z}\left(Q_{1/2}-Q_\parallel\right).
\]
因为横向权是 \((1-\cos^2\theta_3^*)/2=2(1-z)u/\{z[(a+b)^2-4u]\}\)，且张量对该权线性。[第二套独立投影](../src/v20ab_sslong.py)在同一 40 个区上完成[全角判阶](../results/v20ab_sslong.json)。一般 z 可在两半区都采用下文的多项式对数提取。实际全块求和只在 \(z=1/2\) 完成。

## 先消去张量的表观极点

沿用[球面减法](v20ab.md)中的记号。令 \(A=2p_a\cdot K,\ B=2p_b\cdot K,\ u=K^2,\ a=A+u,\ b=B+u,\ S=1-A-B-u,\ X=1-b\)。混合图未测球面有两类正直线 D、E，按测到夸克或胶子分别取 \(l=\lambda,1-\lambda\)，并记 \(h=1-l\)。则
\[
\begin{aligned}
 V&=b+lX=1-hX,& d_D&=uV,& d_E&=u+hA,\\
 \mu_D&=u+(B+lA)/2,& \mu_E&=\mu_D+h(A+S/2).
\end{aligned}
\]
同向和异向混合量 \(c_+,c_-\) 沿用[旧图册第二节](v20ab_closure.md)，分别等于 \(d_D+hA\mu_D+hS(u+lA)/2,\ 2\mu_D\mu_E-c_+\)。特别有
\[
 2c_+=u+Vd_E,\qquad 4(c_+^2-d_Dd_E)=(Vd_E-u)^2 .
\]
所以同向母积分就是 \(\ln(Vd_E/u)/(Vd_E-u)\)，在两项相等时取极限。

[标量化程序](../src/v20ab_reduce.py)先用精确有理函数将所有球面分解为单线、双线、光状端点对数和纯有理项。[换基](../src/v20ab_regbasis.py)将五个自旋分量改写为四个，用垂直分量的恒等式消去第五个。这里 \(\Delta=AB-uS\)。逐个矩收缩前含有 \(\Delta^{-2}\)，但把整个自旋投影与相同的标量函数合并后，分母的这些因子在有理函数域内全部约去。

SS 的自旋权用[纵向二次矩](v20ab_hss.md)。PS 的权重可直接以 \(K_0=X(a+b)/2,\ N^2=(K_0-A)^2+X^2u,\ J=S\Delta\) 表示。\(\langle y^j\rangle\) 是带测量权的环平均，\(y\) 为被测次级腿能量分数。置
\[
 M_2=N^4(K_0^2+J/2),\quad
 M_3=uXN^2K_0(K_0^2+3J/2),\quad
 M_4=u^2X^2(K_0^4+3K_0^2J+3J^2/8).
\]
[程序](../src/v20ab_proj.py)用 \(y^j\mapsto M_j\) 作用于多项式
\[
 y^2\left(1,\ \frac{(Xy-A)^2}{4u},\
 \frac{(Xy-A)((2-X)y-B-2u)}{4u},\
 \frac{((2-X)y-B-2u)^2}{4u}\right).
\]
整体因子 \((uX)^2/N^8\) 留至相空间代换后再乘回。

定义
\[
 f_k(q)=\sum_{j\ge0}\frac{(1-q)^j}{2j+2k+1},\quad
 f_0(q)=\frac{\operatorname{atanh}\sqrt{1-q}}{\sqrt{1-q}},
 \qquad 0<q\le1 .
\]
对单线令 \(q=d/\mu^2,\ R=\mu^2-d\)。精确恒等式
\[
 \frac{f_0(q)}{\mu}=\sum_{j<k}\frac{R^j}{(2j+1)\mu^{2j+1}}+
 \frac{R^k}{\mu^{2k+1}}f_k(q)
\]
把原先 \(R^{-k}\) 的表观高次极点转移到纯有理项，在该项内也全部约去。[计算](../src/v20ab_stablemix.py)对夸克选 \(k_E=2,k_D=3\)，对胶子选 \(0,2\)。原双线的两个二次分母同时出现的项系数也恰好为零。

最后一处重要抵消发生在胶子同向双线。令 \(q=d_Dd_E/c_+^2\)，则
\[
 J_{21}=\frac{\mu_D}{c_+d_D}
 +\frac{\mu_E-\mu_D d_E/c_+}{c_+^2} f_1(q).
\]
\(J_{12}\) 由 D、E 对换得到。[精确合并](../src/v20ab_psfix.py)把 \(J_{21}\) 第一项放入纯有理项后，代表 \(w,v\) 同时趋零的射线从三次幂极降为单极。所有 17 个混合标量系数的逐图判阶记录在[混合阶表](../results/v20ab_psorders.json)。这一步和自旋投影使最终数值求和可用普通双精度。

## 有理坐标与正因子

PP、PG、GP 用 \(p\in(0,\sqrt2-1)\)，令 \(X=2p/(1+p),\ Y=1-p,\ \gamma=p(1-p)/(1+p)\)。在本段 X 表示这条能量变量。所有原来切成两半的变量改用 \(T/(1+T)\) 或 \(1/(1+T)\)，其中 \(0<T<1\)。极点阶不变，展开后只需把对应次数 \(j\) 换成 \(d-j\) 就能切换两端。SS 仍取 \(u=t^2\gamma,\ S=(1-t)(1-\gamma t)\)，分别取 \(r=j/(1+j)\) 和 \(r=1/(1+j)\)。按旧程序的归一，两个半区的数值最后取算术平均。

PS 的坐标取自[四体混合图](v20ab_hps.md)，\(g=wv,\ s=1-t,\ R=1-tg,\ W=(1+w-v+wv)/2,\ D=1-tW\)。有
\[
 X=sR/D,\qquad A=tXW,\qquad u=t^2g,\qquad
 b=t(1-W+sg)/D,\quad N^2=t^2 X^2(w+v)^2/4 .
\]
连同测量雅可比，公共因子为
\[
 \frac{g(1-g)S^2}{4t^4 X^6D^3[(w+v)/2]^8}.
\]
先按 \(a/t\) 做齐次代换，再换成 \(W\) 和 g，精确约去 \(s^j R^j\) 后才展开 w、v。所有系数表在切换端点之前只储存一份。正因子比较时也只使用最后保留下来的分母。初级对 36 个区、SS 低半区 14 个和高半区 26 个、PS 134 个区的最低阶分别见[初级表](../results/v20ab_pporders.json)、[次级表](../results/v20ab_ssorders.json)、[混合表](../results/v20ab_psorders.json)。

非质量方向只剩两类表观单极。GP 的 \(X\to0\) 使两个光状对数相同，而前面的留数相反。混合图的 \(\lambda=0\) 处，胶子的两个端点对数两两相同。夸克的 E、D 单线分别化成 \(-\ln a/(1-a),\ \ln(b/u)/B\)，消掉端点对数的留数，余下的有理项与 Born 减项相消。[精确检验](../tests/v20ab_residue_check.py)逐一验证这两类抵消。允许把这些方向的积分改成有限部矩，保留总量不变。

## 怎样去掉预先切出的极小区间

若一个角函数的 q 在坐标图上接近零，直接提取 \(\ln q\) 会带来 \(-(1-q)^{-k-1/2}/2\)。这个系数在 \(q=1\) 处有假极点。以下处理避免了旧图中极窄的分支切分。

### 含质量极点的图

全部混合图的质量极点都出现在 \(w,v\le1/2\)。此时 \(W,1-W,W-g,D\) 有统一正下界。写 \(\beta=B,\ \alpha=A\)。D、E 空间方向在适当的二维正交基中是
\[
 p_D=(\beta-l\alpha,\,2\sqrt{l\Delta})/2,\qquad
 p_E=p_D+(hS/2,0).
\]
这里 \(\beta\gtrsim t,\ \alpha\lesssim ts,\ \Delta\gtrsim t^2s\)。取足够小的固定正数 \(\varepsilon\)。当 \(ls<\varepsilon\) 时两向量的第一分量都大于常数乘 t。否则第二分量有同样下界。又 \(\mu_D\asymp t,\ \mu_E\asymp t+hS\)。当 \(hS\gg t\) 时 E 的第一分量支配，故两条单线的 q 都与 1 分离。异向双线也成立，因为
\[
 1-q_-\ge |p_D/\mu_D+p_E/\mu_E|^2/4 .
\]
同向双线有
\[
 Vd_E-u=hXt\left[t(1-W)(W-g)/D+lWX\right].
\]
右端的正支撑由 V 和 X 的支撑控制。于是 \((Vd_E-u)/u\) 在需要抽取对数的图中有正下界。若 q 的单项式阶向量为零，则整个图上无需抽取对数。这里和下文的 \(\asymp\) 都表示比值有有限的正上、下界。

SS 的低半区有 \(B\ge A,\ \Delta=t^2(1-\gamma)^2r(1-r)\)。由 \(r\) 接近零或远离零两种情形，结合 l 接近零时的 \(B-lA\) 可得同样结论。

初级两腿的正支撑按[旧图册](v20ab_closure.md)中的 \(A,B,m,W,h,r\) 记号。三个单线空间长度的四倍平方分别为 \(r^2 A^2,r^2 B^2,r^2 t^2(1-\gamma)^2\)。对 PP 的 36 双线置 \(p=h(m+A)(u+B),\ q'=h(m+B)(u+A),\ L=r^2mW\)，有
\[
 4(c^2-d_3d_6)=(p-q')^2+2L(p+q')+L^2
 \asymp r^2[(hmt)^2+mW c].
\]
因为 \(p-q'=hmr(B-A)\)。若 X 远离上端，\(|B-A|\asymp t\)。上端附近 \(W\asymp t^2\)，且 \(c\gtrsim h^2m\)，第二项就能控制第一项。对 PG 和 GP 的 34 双线，置 \(p=h(m+A)H,\ q'=(u+A)(h+rW),\ y=B+W\)，定义
\[
 P=p+q'-2d_3=h(m+A)y+(u+A)(hy+rW).
\]
则
\[
 4(c^2-d_3d_4)=r^2[hmy-W(u+A)]^2+2LP+L^2
 \asymp r^2\{[hmy+W(u+A)]^2+mWP+r^2m^2W^2\}.
\]
因为 \(mWP\ge hmyW(u+A)\)。[支撑检验](../src/v20ab_pporders.py)对所有需抽出角对数的图验证了这些正表达式除以相应的 \(\mu^2\) 或 \(c^2\) 后均有共同的零阶项，故 q 不会逼近 1。

### 其余图

在可能接触 \(q=1\) 的图上给定非负整数 m 和固定非负整数 d，定义
\[
 P_{m,k,d}(q)=(1-q)^d\sum_{j=0}^{m}\frac{(k+d+\tfrac12)_j}{j!} q^j .
\]
若 \(q=\prod_i\xi_i^{a_i}U\) 且 U 为正解析单位，只把
\[
 -\tfrac12P_{m,k,d}(q)\sum_i a_i\ln\xi_i
\]
放入显式对数项。剩余部分按差值精确求得。这个操作保持函数逐点相等。新系数在 \(q=1\) 解析，在 \(q=0\) 除去解析项后至多有 \(q^{m+1}\ln q\) 型余项。

取 \(m=\lfloor\delta n\rfloor\)，对充分小的固定 \(\delta>0\)，这种提取仍给出几何收敛。证明时先乘掉表中列出的所有单极。对 q 远离零的小邻域，剩余系数在复邻域内有 \(C^m\) 上界。靠近零时把差值展开成有限个解析系数乘 \(q^{m+1}\ln\xi_i\)，其中对应 \(a_i\ge1\)，系数同样有 \(C^m\) 界。这里 C 只依赖固定的实图和 d，可由二项级数的余项及解析单位的邻域上界选取。作 \(\xi_i=(1-\cos\theta_i)/2\) 后，次数至多 \(j=\lfloor m/2\rfloor\) 的单方向导数范数不超过 \(C_1^m j!\)。这可对每个 \(\xi_i^p\ln\xi_i\) 因子直接求导，再对其余解析因子用 Cauchy 界。余弦系数分部积分 j 次后带来 \(n^{-j}\)。其余方向插值及有限阶 Mellin 矩只需付出 n 的固定次幂，故 \(\delta\) 足够小时总误差按几何级数下降。此处给的是收敛性证明，未为实算角度选取严格的 C 和 \(\delta\)。实际比较使用低阶 m、不同的 d 和坐标映射。

## 单项式和对数矩

若指数矩阵为 M，旧坐标的正端点比值写成 \(\prod_j\eta_j^{M_{ji}}\)，则每个分子单项式指数 I 变为 \(IM^{\mathsf T}\)。[四维程序](../src/v20ab_pscontract.py)先合并后三个指数相同的项，再逐方向做矩阵乘法，免去了逐节点遍历几十万项的开销。只做相同指数的精确合并，未作低秩截断。

令 \(\eta_i=(x_i/(b_i+(1-b_i)x_i))^{p_i}\)，节点为 \(x_j=\sin^2[(2j+1)\pi/(4n)]\)。每个方向的基多项式 \(L_j(x)=\sum_q d_{jq}x^q\) 为这些节点的 Lagrange 多项式。乘去真实单极，记该方向的单极次数为 \(h_i=0,1\)，质量次数为 \(g_i\)。显式对数次数 \(k=0,1\) 的矩为
\[
 \sum_q \frac{(-1)^k k!d_{jq}}{(1+q-h_i+g_i\nu)^{k+1}} .
\]
若是纯 \(\lambda\) 方向的假单极，则插值 \(xF\)，取 \(h_i=1,\ g_i=0\)，删去 \(q=0\) 项。这个方向没有显式 \(\ln x\)。把这些矩与质量解析单位的 \(\exp(\nu\ln U)\) 相乘，只保留到常数项。[计算程序](../src/v20ab_pssum.py)为每个方向使用各自的极点阶。整张 PS 图册中只有 25 图含质量极点，且至多两个方向有单极。


## 数值检查和复算

[独立节点检查](../tests/v20ab_half_check.py)以高精度直接计算未合并的角向张量，并与新表逐区比较。PP、PG、GP 和 PS 同时检查未平移的密度与一次形式对数平移。SS 检查两次映射的未平移密度。[全部 210 图](../results/v20ab_half_check.json)上，\(|a-b|/(1+|b|)\) 的最大值为 \(1.73\times10^{-14}\) 以内。每图只检查一个内点。这验证了角向化简和雅可比，不能直接给出外层求和的误差。

对 40 个混合低 \(w,v\) 图，直接提取完整角对数并改变 Möbius 尺度。对 94 个其它混合图，先分别尝试不同的对数多项式和尺度。随后保持其它方向不变，逐方向从矩中去掉最高四个余弦模式，比较结果以定位收敛较慢的方向。第一次只调整 61 图，第二次调整其中的 26 图。高、低半区的 SS 也用两套不同映射，在高半区另调整两张收敛较慢的图。两组总和共享部分混合图，不能把两个数的接近解释为两次完全独立的精度认证。

已保存所有装配输入。直接运行 python src/v20ab_half.py 即可重建最终数表。若要从已有的精确有理函数重新求和，先将 build/lib 和 src 加入 PYTHONPATH，将 OPENBLAS_NUM_THREADS 与 OMP_NUM_THREADS 设为 1。在项目目录使用以下命令。临时系数表都在 build 中。已有 build/v20ab_pspol 时，pstables 会复用已生成的表。

~~~powershell
python src/v20ab_proj.py qp gp qs
python src/v20ab_pptensor.py make 40 refine
python src/v20ab_pptensor.py 42 --map
python src/v20ab_pporders.py
python src/v20ab_sspoly.py --save
python src/v20ab_sspoly.py --save --high
python src/v20ab_ssorders.py
python src/v20ab_sslong.py
python src/v20ab_sstotal.py main alt refine
python src/v20ab_pschange.py qp gp
python src/v20ab_psfix.py
python src/v20ab_pstables.py --all
python src/v20ab_psorders.py
python src/v20ab_pssum.py 18 --map
python src/v20ab_psregular.py 18
python src/v20ab_psadapt.py main alt
python src/v20ab_psradial.py base embed refine
python src/v20ab_half.py
python tests/v20ab_half_check.py
~~~

四个原始角向有理表在 data/v20ab_reduce_*.json，由 python src/v20ab_reduce.py pp pg q g 重建。全流程还使用[旧装配表](../results/v20ab_closure.json)中的独立匹配值和零质量检验目标。原定质量谱积分只用于保留对照列。
