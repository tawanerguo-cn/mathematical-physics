# RR 两条内部间隔的低维 Euler 积分

本节处理 [12 的高斯投影](../src/v20backgap12_gauss.py)中 \(n\le3\) 的全部族，以及文末列出的特定四维族。参数为 \(b=-\epsilon\)，每个 k 和颜色独立计算。返回值仅包括上游传入的径向核与 \(e^{-2\gamma_E b}\Gamma(F-2b)\)。Mellin、角度和其它外部权重均由上游合并。

以 \(x=(r,s,\lambda_1,\ldots)>0\) 为正坐标，测度为各变量的 dlog 乘积。任一颜色的积分核为
\[
 e^{-2\gamma_E b}\Gamma(F-2b)
 (rs)^{1+b}r^{a\eta}s^{c\eta}\,
 \frac{U^{2b-u}V^{-3b-v}N(x,b)}{\prod_{i=1}^7 B_i^{d_i}},
 \qquad B=(1,r,1+r,s,1+s,r+s,1+r+s).
\]
\((a,c)\) 遍历 \((-2,3,-1)\) 的六个有序不重复二元组，总结果取平均。令 \(\eta=\tau b\)，先取 \([\tau^0]\)，随后按 b 展开。对每个固定非零 b，替换并不改变 \(\eta\) 的常数项。计算中把所有斜率写成 \(\lambda_0+\lambda_1\tau\)，同时保留必要的正次项，以免漏掉极点乘导数的贡献。

## 一　降到两个积分变量

以下先记 \(p=r+s,\ Q=1+r+s\)。将 \(N\) 的每个单项式中的 r、s 与显式的整数幂和 \(B_2,B_4\) 合并，得到 \(r^i s^j\)。把其它 \(B_i^{-d_i}\) 暂时保留。若有一个 Schwinger 变量 x，记它在分子中的幂为 L。下表的第一列与[输入程序](../src/v20backgap12_pre.py)中的掩码标签对应。

| 族 | U | V |
|---|---|---|
| A7 | \(1\) | \(Q\) |
| A7_C1 | \(1+px\) | \(Q(1+px)\) |
| A1_A6 | \(x^2\) | \(x(p+x)\) |
| A1_C7 | \(Qx^2\) | \(Qx(p+Q^2x)\) |
| A1_A7 | \(x^2(1+x)\) | \(x(p+Qx)\) |
| A3_C1 | \(rx\) | \(s+(p^2+r)x\) |
| A3_C7 | \((1+r)x(1+Qx)\) | \((1+Qx)(s+Q^2x)\) |
| A3_A5 | \(x(1+x)\) | \(x+(1+x)(rx+s)\) |

对 A7_C1 积掉 x 给 \(p^{-L}\mathrm B(L,u+v-L+b)Q^{-v-3b}\)。A1_A6 和 A1_C7 置 \(m=L-2u-v\)，均含
\[
 p^{m-v-2b}\mathrm B(m+b,v-m+2b).
\]
后者另乘 \(Q^{-u-v-2m-3b}\)。A3_C1 记 \(m=L-u\)，得到
\[
 r^{2b-u}s^{m-v-b}(p^2+r)^{-m-2b}\mathrm B(m+2b,v-m+b).
\]
这些 Beta 等式从独立指数的收敛域亚纯延拓。整数移位在有理函数域处理，最后一次性展开剩余的 \(\Gamma(1+\lambda b)\)。

通常取 \(t=p/Q,\ w=s/p\)，有 \(dr\,ds/(rs)=dt\,dw/[t(1-t)w(1-w)]\)。此时
\[
 1+r=\frac{1-tw}{1-t},\qquad
 1+s=\frac{1-t(1-w)}{1-t}.
\]
A3_C1 改用 \(t=1/Q\)，故 \(p^2+r=pQ(1-tw)\)。该族没有 \(1+r,1+s\) 分母。

A3_C7 取 \(T=s/Q,\ X=r/(1+r),\ t=1-T,\ w=(1+Qx)^{-1}\)。这里只有 \(s,Q\) 可能在分母。X 积分为
\[
 \mathrm B(i+(1+a\tau)b,\ -i-j+L+v+d_7+(1-(a+c)\tau)b).
\]
A3_A5 实际输入仅一个单项式，\(i=j=0,\ L=1,\ u=0,\ v=1\)。先积 r、s 后积 x 得到
\[
 \frac{\Gamma((1+a\tau)b)\Gamma((1+c\tau)b)
       \Gamma(1+(1-(a+c)\tau)b)}{\Gamma(1+3b)}
 \mathrm B(c\tau b,a\tau b).
\]
此式尚需乘最初的外部 Gamma 与分子中 b 的多项式。

A1_A7 换 \(g=x/(1+x)\)，再把 \((1-g)^{3u+2v-L-1}\) 作有限展开。定义
\[
 K_d(m,n;t)=\int_0^1 g^{m+b}(t+(1-t)g)^{n-db}\,dg,\qquad
 F_d(t)=b K_d(-1,0;t).
\]
该族取 \(d=3\)，初始 m 为 \(L-2u-v-1\)，n 为 \(-v\)。两条递推由 \(g^{m+1+b}(t+(1-t)g)^{n-db}\) 及 \(g^{m+1+b}(t+(1-t)g)^{1-db}\) 的全导数给出，
\[
 \begin{aligned}
 (m+n+1+(1-d)b)K_d(m,n)-t(n-db)K_d(m,n-1)&=1,\\
 (m+1+b)t K_d(m,0)+(m+2+(1-d)b)(1-t)K_d(m+1,0)&=1 .
 \end{aligned}
\]
于是只剩 1 与 \(F_d\)。对 \(F_d\) 有
\[
 dF_d=b\bigl(((1-d)F_d-1)d\log t+(1-F_d)d\log(1-t)\bigr).
\]
这里 d 在下标或系数中表示整数，在微分式前表示微分算子。对 \(d=2,3\) 的 \(t\to0\) 对数常数项，由 \(g\asymp1\) 和 \(g\asymp t\) 两区分别得到
\[
 \operatorname{Reg}_0 F_d=\frac{1}{1-d}+
 \frac{d}{d-1}\frac{\Gamma(1+b)\Gamma(1+(d-1)b)}{\Gamma(1+db)} .
\]

## 二　Euler 投影与辅助参数

抽掉有理幂后，标量部分是
\[
 [t^\alpha(1-t)^\beta w^\gamma(1-w)^\delta (1-tw)^p(1-t(1-w))^q]^b .
\]
表中暂用 \(p,q\) 表示最后两个因子的斜率，并记 \(S=(a+c)\tau,\ A=a\tau,\ C=c\tau\)。

| 族 | \(\alpha,\beta\) | \(\gamma,\delta\) | \(p,q\) |
|---|---|---|---|
| A7，A7_C1，A1_A7 | \(2+S,1-S\) | \(1+C,1+A\) | \(0,0\) |
| A1_A6 | \(S,-S\) | \(1+C,1+A\) | \(0,0\) |
| A1_C7 | \(S,3-S\) | \(1+C,1+A\) | \(0,0\) |
| A3_C1 | \(1-S,1+S\) | \(C,3+A\) | \(-2,0\) |
| A3_C7 | \(4-C,1+C\) | \(2,2\) | \(-3,0\) |

若含 \(F_d\)，把相应矩阵加在标量斜率乘单位矩阵上。令 w 方向四个根为 \(0,1,1/t,1-1/t\)，残数为 \(M_i\)。对系统向量 \(\Phi\)，取 \(J_i=b\int_0^1\Phi\,dw/(w-\alpha_i)\)。IBP 将多项式和高次极点依次降到 J。两端由独立指数正则后没有边界项。对 t 微分得到
\[
 dJ_i=b\Omega J_i+b\sum_{j\ne i}M_j(J_i-J_j)\,d\log(\alpha_i-\alpha_j).
\]
\(\Omega\) 是扣掉全部 \(d\log(w-\alpha_i)\) 后留下的 t 联络，包含从 \(1-tw\) 和 \(1-t(1-w)\) 抽出的 t 因子。因此 t 的字母只有 \(0,1,2\)。

在 \(t\to0\) 时两个移动根远离路径，前两个 J 由直接 Beta 初值给出。对最终系统 \(dY=b\sum H_iY\,d\log(t-i)\)，其常数初值为 \(Y_0\)。若 \(R_i\) 为逐阶正则化的 \(b\int_0^1 Y\,dt/(t-i)\)，则实际投影为
\[
 R_i+\mathbf1_{i=0}H_0^{-1}Y_0
 -\mathbf1_{i=1}H_1^{-1}\left(Y_0+\sum_jH_jR_j\right).
\]
起点的逆只在实际初值所在的子空间上求。用 [0、1、2 的端值表](../src/v20vseries_uvred.py) 逐字求到权四，并检验 \(\sum H_i J_i=0\)。见[有理降阶](../src/v20backdual_form.py)与[两层投影](../src/v20backdual_period.py)。

若只有 \(\tau^{-1}\) 极点，则有理权重和联络保留到 \(\tau^1\)，使用
\(\left(\begin{smallmatrix}M_0&M_1\\0&M_0\end{smallmatrix}\right)\) 作用在 \(([\tau^0]Y,[\tau^{-1}]Y)\) 上。正式求端点逆以前，还须计算到 \(\tau^1\) 的初值。两个端点连续产生极点时，改保留 \(\tau^{-2},\ldots,\tau^2\) 五层，最后读取其中 \(\tau^0,\tau^{-1},\tau^{-2}\) 三层。初始正则化投影中每消去一维引入的 b 均在装配时除回。

## 三　七个四维族

**可先作一次 Beta 积分的四族。** 对 A1_A6_C1、A1_A7_C1、A1_C1_C7、A3_C4_C7，设额外的 C1 或 C4 参数为 z，原参数仍为 x。U、V 相对第一节对应低维核都多出共同因子 \(1+d z\)，其中 d 依次为
\[
 \frac p x,\quad \frac p x,\quad \frac{p}{Qx},\quad
 \frac{1+r}{1+Qx}.
\]
若 z 的分子幂为 Y，显式乘 \(d^{-Y}\mathrm B(Y,u+v-Y+b)\)，其余按第一节的递推即可。这里的 p 仍为 \(r+s\)。[四维 Beta 规约](../src/v20backdual_four.py)用到了六取向平均的化简。这四族的极点分母至多有一个纯 \(\tau\) 因子，前三族只能来自 \((a+c)\tau\)，最后一族只能来自 \(c\tau\)。其余系数均在 \((a\tau,c\tau)=(0,0)\) 正则，所以有限项中只有常数加上线性式除以 \(a+c\) 或 c。利用 \(\langle a/(a+c)\rangle=1/2,\ \langle a/c\rangle=-1/2\)，分别可直接取 \((a,c)=(1,1),(-1,2)\)。

**A7_C1_C2。** 记 C1、C2 的参数为 x、y，分子幂为 X、Y。令 \(H=u+v\)，
\[
 U=1+px+(1+s)y+sQxy,\quad V=QU,\qquad
 \xi=\frac{r}{p(1+s)}
 =\frac{(1-t)(1-w)}{1-t(1-w)}.
\]
先积 x，再令 \(g=1/[1+(1+s)y]\)，余式除去常见因子
\(Q^{-v-3b}p^{-X}(1+s)^{-Y}\mathrm B(X,H-X+b)\) 后为
\[
 \int_0^1 g^{H-Y-1+b}(1-g)^{Y-1}(1-\xi+\xi g)^{-X}\,dg .
\]
按全导数降至常数和 \(F=b\xi\int_0^1g^b\,dg/(1-\xi+\xi g)\)。令 \(\lambda=(1-\xi)/\xi\)，则
\[
 dF=b(F\,d\log\lambda-d\log(1-\xi)).
\]
先取 t 零极限，再取 w 零极限。此时 F 的对数常数项为 \(1-\Gamma(1+b)\Gamma(1-b)\)，由 \(g\sim1\) 与 \(g\sim\lambda\) 两区得到。w 末端的 F 在 \(w=1\) 消失。所需矩阵及端点计算见[两条 C 边的投影器](../src/v20backdual_c12.py)。

**A1_C2_C7。** x、y 依次表示 C7、C2 参数，幂为 X、Y。此时
\[
 U=x(Qx+(1+s)y),\qquad
 V=Qx(p+Q^2x)+y(r+Q^2(1+s)x).
\]
取 \(y=xQ z/(1+s),\ g=1/(1+z),\ m=X+Y-2u-v\)，对 x 作 Beta 积分。提出
\[
 Q^{Y-u-v-2m-3b}p^{m-v-2b}(1+s)^{-Y}\mathrm B(m+b,v-m+2b),
\]
余下
\[
 \int_0^1g^{H-Y-1+b}(1-g)^{Y-1}(\xi+(1-\xi)g)^{m-v-2b}\,dg .
\]
这正是第一节 \(K_2\) 的有限和。现在 t、w 交点处 \(F_2(1)=1\)，w 末端的逆和 t 起点的逆可能各产生一次 \(\tau^{-1}\)。故[程序](../src/v20backdual_c27.py)保留五层到两端逆结束。

**A1_A7_C2。** x、y 依次表示 A7、C2 参数，幂为 X、Y，仍记 \(m=X+Y-2u-v\)。原多项式为
\[
 \begin{aligned}
 U&=x[x(1+x)+(1+(1+s)x)y],\\
 V&=x(p+Qx)+(r+Q(1+s)x)y .
 \end{aligned}
\]
取 \(g=y/(x+y)\)，\(z=x(1+sg)\)，\(\xi=t(1-wg)\)。此时 \(U=x^2(1+z)/(1-g),\ V=xQ(\xi+z)/(1-g)\)。令 \(z=h/(1-h)\)，h 积分正是 \(K_3(m-1,-v;\xi)\) 插入 \((1-h)^{3u+2v-X-Y-1}\)。提出 \(Q^{-v-3b}(1-t)^{m+b}\)，余下 g 的有理权重
\[
 g^{Y-1}(1-g)^{u+v-Y-1}(1-\xi)^{-m}
\]
乘上刚得到的 K 有理组合。纯向量为
\[
 \Phi(g)=\left(\frac{1-g}{1-\xi}\right)^b(1,F_3(\xi))^\mathsf T .
\]
内层根为 \(1,1/w,-(1-t)/(tw)\)，残数分别为单位矩阵、\(d\log\xi\) 的矩阵及 \(d\log(1-\xi)\) 的矩阵。与前两层不同，\(g=0\) 的端值不为零。若 \(J_i=b\int_0^1\Phi(g)\,dg/(g-\alpha_i)\)，则有
\[
 \sum_i M_i J_i=-\Phi(0).
\]
移动字母方程要加 \(-b\,d\log\alpha_i\,\Phi(0)\)。IBP 原函数用 \((g-\alpha_i)^{n+1}-(-\alpha_i)^{n+1}\)，以免遗漏此端值。w、t 的切向起点按次序为
\((-1,-\operatorname{Reg}_0 F_3,0,0,0,0)\)。
余下两层仍在第二节字母表内。[实现](../src/v20backdual_nested.py)将 g 的分子先统一到共同分母，再对每个重极点直接取所需阶数的泰勒展开，避免逐单项式的中间膨胀。

## 四　分表、独立检查和复算

[低维主表](../results/v20backdual.json)含 k=3 的四个族及 k=2 的八个族。totals 先以 k 的字符串、再以颜色的数字字符串索引。每条数组依次为 \(b^{-4},b^{-3},b^{-2},b^{-1},b^0\)。families 在 k 与颜色之间再以族名索引。额外表均不计入该文件。每张额外表的 totals 直接按颜色的数字字符串索引，rows 另给颜色、b 次数加四、常数编号和有理系数。常数顺序为
\[
 (1,\zeta_2,\zeta_3,\zeta_2^2,L,L^2,L^3,\zeta_2L,
   L^4,\zeta_2L^2,\zeta_3L,\operatorname{Li}_4(1/2)),\qquad L=\log 2.
\]

| 额外表文件名中位于 v20backdual 与族名之间的部分 | 来源 | 覆盖 |
|---|---|---|
| _2_ 或 _3_ | [原始高斯族](../src/v20backgap12_gauss.py) | 第三节的七个四维族各两表 |
| _m_2_ | [第一次反射](../src/v20backgap12_mirror.py) | A7_C1、A1_A7_C1、A1_A6_C1、A1_C1_C7、A7_C1_C2、A1_C2_C7 |
| _m_3_ | 第一次反射 | A7_C1、A1_C1_C7、A7_C1_C2、A1_C2_C7 |
| _s_2_ 或 _s_3_ | [再次分拆](../src/v20backgap12_recast.py) | A1_A7_C2、A1_C2_C7 两个 k，另有 A7_C1_C2 仅 k=3 |

以 \(k=2\) 的低维 FFF 为例，
\[
 -\frac{41}{8b^4}-\frac{143}{48b^3}
 -\frac{503\pi^2+55}{144b^2}
 +\frac1b\left(-\frac{1423\pi^2}{288}+\frac{7555}{432}+\frac{185}4\zeta_3\right)
 -\frac{6643\pi^4}{2880}-\frac{4943\pi^2}{288}
 +\frac{47453}{2592}+\frac{9337}{72}\zeta_3 .
\]
这是低维分表之和，单独不代表完整 RR。

[校验程序](../tests/v20backdual_check.py)用两条不同调节方向比较 50 个可独立作 Beta 积分的 Laurent 系数。特别地，若 t 权的两个指数之和为 \(3b\)，\(F_3(t)\) 的 t 平均由 Gauss 求和降为 \(1/(1-\beta)\)，其中第二个指数为 \(\beta b\)。A3_C1 的一例则用 \(\alpha+\beta=2\) 把 t 积分化成 \((1-w)^{-\alpha b}\) 乘 Beta。另取各变量的平坦测度，检查常数及一次对数矩，用到了
\[
 \int_0^1dt\,dw\,\ln(1-tw)=\zeta_2-2,\qquad
 \int_0^1dt\,dw\,dg\,\ln(1-t+twg)=2\zeta_3-3 .
\]
两者分别由先积 t、再逐项积分所得。低维总表除纯 Gamma 的 A3_A5 外，还把逐取向计算改为解析方向平均并预先压缩有理分子，共比较 385 个条目。高次极点用原函数与部分分式在有理点核对，Gauss 整数移位则和高精度超几何函数独立比较。测试覆盖的是降维和代表性恒等式，未对表中每个积分进行独立数值积分。

在项目目录下设置 Python 3.12 环境，使用已有的输入表。以下逐条命令依次写出主表、四维 Beta 族、镜像、两类超几何族、第三轴族和二次分拆表，最后运行检查。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:PYTHONUTF8="1"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
python src/v20backdual.py
python src/v20backdual_four.py
python src/v20backdual_mirror.py
python src/v20backdual_c12.py
python src/v20backdual_c27.py
python src/v20backdual_nested.py
python src/v20backdual_recast.py
python tests/v20backdual_check.py
~~~

## 五　再次分拆后的五维 A1_A2_C1_C2

另有一张[五维表](../results/v20backdual_s_2_A1_A2_C1_C2.json)，来自第二次分拆的 k=2。它不在第四节的主表或四维表中。以下是这个族的单独求法。

置 \(x=\lambda_1,\ y=\lambda_{14},\ z=\lambda_{15}\)，以及
\[
 W=(1,1/(s z),1/(r s y),1/(r x)),\qquad
 a=(0,1,1+s,1+s+r).
\]
原多项式恰为
\[
 U=xyzrs\sum_i W_i,\qquad
 V=xyzrs\sum_{i<j}W_iW_j(a_i-a_j)^2 .
\]
因此三个参数可按共线四点的星形公式积分。具体地，保留原始 basis 中每个 \(x^X y^Y z^Z U^{2b-u}V^{-3b-v}\) 项，定义
\[
 H=u+v,\qquad n=(X+Y+Z-2u-v,H-Z,H-Y,H-X).
\]
则 \(\sum n_i=H+v\)。设
\[
 \langle f\rangle=\frac{2}{\pi C_b}\int_{\mathbb R}dq\int_0^\infty dh\,
 h^{2b}\prod_i|\omega-a_i|^{-2b}
 \frac{f(\omega,\bar\omega)+f(\bar\omega,\omega)}{2},\quad
 C_b=\frac{\Gamma(1/2+b)}{\sqrt\pi\Gamma(1+b)},\quad\omega=q+ih.
\]
作正高斯配方并积去公共尺度，即得三参数的 dlog 积分为
\[
 r^{H+b-X-Y}s^{H+b-Y-Z}
 \frac{\prod_i\Gamma(n_i+b)}
 {\Gamma(v+3b)\Gamma(1+b)(1/2+b)_{H-1}}
 \left(-\frac14\right)^{H-1}
 \left\langle(\omega-\bar\omega)^{2H-2}
 \prod_i|\omega-a_i|^{-2n_i}\right\rangle .
\]
上游这个族的原始 R 恒为零，故带回导数升阶乘后 \(\Gamma(-2b)(-2b)_u(1+3b)_{v-1}/\Gamma(v+3b)=\Gamma(u-2b)/\Gamma(1+3b)\)。连同上式中其余因子，光滑 Gamma 部分统一为 \(e^{-2\gamma_E b}\Gamma(1-2b)\Gamma(1+b)^3/\Gamma(1+3b)\)。

令 \(f_i=1/(\omega-a_i)\)，基向量为 \(Y_{ij}=b\langle f_i\bar f_j\rangle,\ i<j\)，且 \(S_i=\sum_{j\ne i}Y_{ij}\)。因共轭对称有 \(Y_{ji}=Y_{ij}\)。单个复部分分式可能产生新的角极点。将权重中的四个 b 同时改成 \(\mu=b+\delta\)，但保持 \(h^{2b}\) 不变。记 \(B(f,g)=\langle f(\omega)g(\bar\omega)\rangle_\mu\)。对复导数作分部积分，结合关于实轴的反射给出
\[
 B(f',g)=\mu\sum_l B(ff_l,g)
 -b\left\langle\frac{f(\omega)g(\bar\omega)-g(\omega)f(\bar\omega)}
 {\omega-\bar\omega}\right\rangle_\mu .
\]
特别有 \((b-\mu)B(f_i,f_i)=\mu\sum_{j\ne i}B(f_i,f_j)\)。小圆上的径向积分同时给出 \(S_i=\prod_{j\ne i}|a_i-a_j|^{-2b}\)。这里 50 种模板均有 \(0\le n_i\le\min(2,H-1)\)。分别对 \(\omega,\bar\omega\) 作部分分式，至多出现双极，且分子的零点排除了同一根处的双边极。[角 IBP 程序](../src/v20backdual_star_ibp.py)用上式降阶，保留 \(\delta^{-1}\) 及常数项直到合并，逐个检查对角极点消失。

由同一恒等式得到[六维联络](../src/v20backdual_star.py)，记 \(d_{ij}=|a_i-a_j|\)，
\[
 dY_{ij}=b\sum_{k\ne i,j}\left[
 (Y_{kj}-Y_{ij})\,d\log d_{ik}+(Y_{ik}-Y_{ij})\,d\log d_{jk}\right]
 -b(S_i+S_j)\,d\log d_{ij}.
\]
最后一项来自对角极点的有限项。在 \(t=p/Q\to0\) 时后三点并合，连到第零点的三项主阶相等，且 \(S_0\to1\)，故常数均为 \(1/3\)。再取 \(w=s/p\to0\)，四个 \(S_i\) 的对数常数项都为 1，解得其余三个 \(Y_{ij}\) 也均为 \(1/3\)。六条距离按编号 01、02、03、12、13、23 分别为 \(1,1+s,Q,s,p,r\)，仍在第二节字母表内。两条外轴的端点逆先后可能达到一阶和二阶的 \(\tau\) 极点，因此此处保留 \(\tau^{-3},\ldots,\tau^3\) 七层。

本族的色 0 为
\[
 \frac1{2b^3}+\frac{73}{12b^2}
 +\frac1b\left(-\frac{61}{6}+\frac{\pi^2}{36}\right)
 -\frac{71\pi^2}{24}+\frac{17}4+68\zeta_3+O(b).
\]
原分子逐行给色 1、2 与色 0 的比为 \(-3/2,1/2\)，其余颜色为零。

[独立检查](../tests/v20backdual_star_check.py)对每个残数验证交叉对易和平坦关系。取 \(b=1/4\)，在 \((r,s)=(1,1),(0.8,1.25)\) 两点，对 50 种模板分别作三维射影积分和上半平面直接积分。两者最大相对差 \(4.67\times10^{-15}\)，角 IBP 对后者的最大相对差 \(8.66\times10^{-15}\)。直接角积分的有限差分与联络的一阶导数最大绝对差 \(2.31\times10^{-12}\)。[数值记录](../results/v20backdual_star_check.json)仅检查固定 r、s 的内部核。完整五维积分没有第二次独立数值求值。

~~~powershell
python src/v20backdual_star_ibp.py
python tests/v20backdual_star_check.py
~~~

本目录中以 v20backdual 开头的结果只覆盖上述指定分支。再次分拆中剩下的 A1_A6_C1_C2、A1_A7_C1_C2、A1_C1_C2_C7 与 A1_A7_C2_C4 均未在这套程序中求值，各分支须由上游按其分解表装配。
