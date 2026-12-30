# 反冲三体积分给出的 25 个全连通 RR 分母

固定探测器为零基标号 0、1。用每个传播子子集在其内部连边，取含掩码 28、所有五条腿都连通、且传播子掩码只来自
\[
 \{3,5,12,13,20,21,24,28,29,30\}
\]
的原始 RR 行。[汇总](../results/v20rec_answer.json) 给出 25 形、35,593 项的 Born 归一裸贡献。用 \(b=-\epsilon\)，每列按 \(b^{-6},\ldots,b^0\) 排列。角变量是 \(z=(1-\cos\chi)/2\)，C 参数矩对密度乘 \(6z(1-z)\)。[输入](../src/v20input.py) 已合并所有无序测量对。下文采用同一角权，求和时不再乘十。

|分表|原始零基行号|项数|额外的混合质量|
|---|---|---:|---|
|[plain](../results/v20rec_plain.json)|153、163、598、620、624、629|4,193|无|
|[mixed5](../results/v20rec_mixed5.json)|112、120、535、574、582|7,956|5|
|[mixed13](../results/v20rec_mixed13.json)|151、160、161、165、596、614、618|8,498|13 或 21|
|[joint](../results/v20rec_joint.json)|104、519、560|5,167|5 和 13|
|[two](../results/v20rec_two.json)|110、116、531、555|9,779|5、13 或 21，以及连接到第三条反冲腿的一条内部传播子|

597、619、623、628 的掩码并集为 29，探测器 1 孤立。这四形在 [v18 的跨分量积分](v18split.md) 内，本次[单独计算](../results/v20rec_already_in_v18.json)，汇总时已排除。含 28 的 97 个全连通形另有 72 个含 7、10、15、23、26 中的至少一个，本表不覆盖它们。

## 外层两次积分

记 \(h=1+b\)，\(x,y\) 为探测器的能量分数，\(g=zxy\)，\(M=Q-p_0-p_1\)，\(m=M^2=1-x-y+g\)，\(A=x-g,\ B=y-g\)，\(Z=gm/(AB)\)。星号角在 M 静系测量，故 \(Z=z^*_{01}\)。[CDR 约定](cdr_phase.md) 给出共同系数和外层测度
\[
 \frac{e^{-3\gamma_E b}}{2h}
 \left(\frac{\Gamma(h)}{\Gamma(2h)}\right)^3
 \frac{\mathrm B(2h,h)}{\mathrm B(h,h)}
 [z(1-z)]^b (xy)^{2h}m^{2h-1}\,dx\,dy .
\]
剩余三体平均归一至 1。后文用有理函数和只有一个变量 t 的向量函数消去该平均。每项写成
\[
 g^p A^a B^c m^d (1-y)^i(1-x)^j H(t),\qquad
 t=\frac{A}{1-y},\quad j=0,-1.
\]
掩码 29、30 分别对应 \(1-y,1-x\)。引入 \(X=(1-y)/(1-zy)\)，则
\(x=tX,\ y=(1-X)/(1-zX),\ m=(1-y)(1-t)\)。
对 \((1-zx)^c\) 作有限二项展开。第 n 项取
\[
 L=2h+1+p+a+n,\quad J=2h+1+p+c,\quad R=2h+d,\quad
 F=L+R+i,\quad D=R+i+a,\quad K=D+J .
\]
其余因子为
\[
 (-1)^n{c\choose n}z^{p+n}(1-z)^D
 \int_0^1 \frac{X^{F-1}(1-X)^{J-1}}{(1-zX)^K}dX
 \int_0^1 t^{L-1}(1-t)^{R-1}(1-Xt)^j H(t)dt .
\]
这是[角求解器](../src/v20rec_kernel.py)的输入形式。若 \(H=1,j=0\)，得到两个 Beta 乘
\({}_2F_1(F,K;F+J;z)\)。若 \(H=1,j=-1\)，内层为
\(\mathrm B(L,R){}_2F_1(1,L;L+R;X)\)。

一般情况可用同一个递推去掉积分。设
\(Y'=(P/u+Q/(u-1))Y\)，权 \(u^{\alpha-1}(1-u)^{\beta-1}\) 下的向量矩为 \(\mu_n\)。对 \(u^{\alpha+n}(1-u)^\beta Y\) 积分分部，令 \(D_0=P+\alpha I,\ E_0=D_0+Q+\beta I\)，有
\[
 (E_0+nI)\mu_{n+1}=(D_0+nI)\mu_n .
\]
核 \((1-\xi u)^{-k}\) 的积分就是
\(G(\xi)=\sum_{n\ge0}(k)_n\mu_n\xi^n/n!\)。
令 \(\theta=\xi\partial_\xi\)，则
\[
 \theta(\theta-1+E_0)G
 =\xi(\theta+k)(\theta+D_0)G .
\]
\(k=1\) 时直接用
\((1-\xi)\theta G=(1-E_0+\xi D_0)G+(E_0-I)\mu_0\)。
该系统在 \(1/2\) 用级数定初值，再用 [Fuchs 递推](../src/v20rv_fuchs.py) 到各角点。C 矩对末层系统作 \(\alpha=h+1+p+n,\ \beta=h+1+D\) 的 Beta 积分，另乘 6。保留完整非整数端点幂至此步之后。

每个 \(\mu_0\) 用半区间求和。左半区间矩 \(L_n\) 满足
\((D_0+nI)L_n=(E_0+nI)L_{n+1}+2^{-\alpha-\beta-n}Y(1/2)\)，右半交换两端点。用递推时尾部按几何速度消失。若非物理解产生共振，可直接代入物理解的原点级数 \(u^\rho\sum c_n u^n\)，每个单项积成不完全 Beta。最后四形还在中间 t 积分的首个指数上加正移位 \(2^{-\lfloor N/2\rfloor}\)，随级数阶数 N 一起取极限。在大实 h，原始积分本身对这个额外指数在零点附近全纯，移位只用来避开递推矩阵的奇异解。

## 三条反冲腿的张量平均

反冲腿重新标成 \(k_0,k_1,k_2\)。若出现 \(s_{0k_1k_2}\)，总是把互补腿作为 \(k_0\)。设 \(w=2M\cdot k_0/m\)，三边 \(s_{k_1k_2},s_{k_0k_2},s_{k_0k_1}\) 除以 m 得 \(1-w,ws,w(1-s)\)。Dirichlet 分布给独立的 \(w\sim\mathrm{Beta}(2h,h)\)、\(s\sim\mathrm{Beta}(h,h)\)。\(u=z^*_{0k_0}\sim\mathrm{Beta}(h,h)\)。另一个探测器的夹角为
\[
 u'=u+Z-2uZ-2\sqrt{u(1-u)Z(1-Z)}\,C,
 \qquad E[C^{2j}]=(1/2)_j/(h)_j .
\]
以 \(k_0\) 的方向为轴，\(2\mathbf k_1/\sqrt m\) 的纵向分量是 \((2-w)s-1\)，横向长度是 \(2\sqrt{(1-w)s(1-s)}\)。横向单位向量 q 在 \(2h\) 维空间等方，偶次积用全部配对求和除以 \(2^j(h)_j\)。两条探测器方向的横向点积是 \(2(u+u'-2uu'-Z)\)。由此 [tensor](../src/v20rec.py) 对全部多项式作精确投影。若只多掩码 5，取其反冲腿为 \(k_0\)，分母正好是 \(Awu\)。所有负幂仍由
\[
 E_{\mathrm{Beta}(\alpha,\beta)}[s^i(1-s)^j]
 =\frac{(\alpha)_i(\beta)_j}{(\alpha+\beta)_{i+j}}
\]
处理。[有理系数表](../src/v20rec_exact.py)统一清分母，分子分母的多项式都按 b 升幂保存。

### 单个三腿混合质量

写 \(d_0=1-w,\ r_0=w(1-u),\ l=wu\)，三者仍服从 Dirichlet\((h,h,h)\)。混合质量满足
\[
 s_{0k_1k_2}=(1-y)\Delta,\qquad \Delta=d_0+t r_0 .
\]
将 \(u^k\) 展开为 \(1-r_0/w\) 的 k 次幂，对 \(r_0^\ell/\Delta\) 作多项式除法，再用 \(w+d_0=1\) 部分分式，余下只需 \(I_q=E[d_0^q/\Delta]\) 与 \(H_j=E[w^{-j}/\Delta]\)。因 \(d_0+r_0\) 与 \(d_0/(d_0+r_0)\) 独立，
\[
 (1-t)I_q=E[d_0^{q-1}]
 -t\frac{2h+q-2}{3h+q-2}I_{q-1},
 \quad I_0=H_0=\frac{3h-1}{2h-1}{}_2F_1(1,h;2h;1-t).
\]
在 w 上积分分部给
\[
 (t\partial_t+2h-j)H_j=(3h-j-1)H_{j-1}.
\]
由大 h 下原点有界性选解。\(H_0\) 的两个原点指数是 \(0,h-1\)，递推对指数 \(\rho+n\) 的系数乘 \((3h-j-1)/(2h-j+\rho+n)\)。在 \(t=1\) 处用普通级数并在 \(1/2\) 匹配。[程序](../src/v20rec_triple.py)最多用到 \(j=4\)。

### 同时有掩码 5 和三腿混合质量

改用 \(a=d_0+r_0,\ v=r_0/a,\ l=1-a,\ r=1-v\)。则 \(a,v\) 独立服从 Beta\((2h,h)\)、Beta\((h,h)\)，且 \(\Delta=a(r+tv)\)。定义 \(b'=s_{0k_1}/(Aa)\)，在 \(k_1+k_2\) 静系它服从 Beta\((h,h)\)。记 \(U=s_{k_0k_1}/m\) 和 \(w=v+lr\)。给定 \(b'\) 后
\[
 U=v b'+lr(1-b')+2\sqrt{vlr b'(1-b')}\,C .
\]
设 \(X_i=s_{0k_i}/A=(l,ab',a(1-b'))_i\)，\(e_i=2M\cdot k_i/m=(w,ar+U,1-U)_i\)。绕探测器 0 平均探测器 1 的方向。\(s_{1k_i}/B\) 的均值为 \((1-2Z)X_i+Ze_i\)，每次 Wick 配对的分子为
\[
 2Z(1-Z)\left(e_i X_j+e_j X_i-2X_iX_j-s_{k_ik_j}/m\right).
\]
若没有 \(U\) 或 \(w-U\) 的分母，[joint](../src/v20rec_joint.py) 用 Beta 矩完成全部角平均，余下 v 积分按 \(I_q\) 递推。

最后四形的附加传播子为 \(W=U\) 或 \(W=w-U\)。[角约化](../src/v20rec_two.py) 把 \(b'^j W^k\) 按 \(j,k\) 的符号处理。只要一侧为非负次，就在另一侧固定后作上面的有限多项式平均。若两侧都是负一次，用[两方向球面核](v18split.md)
\[
 E[1/(b'W)]=\frac{2(2h-1)}{(h-1)w}\,K(\xi),\qquad
 K(\xi)={}_2F_1(1,1;h;\xi),\qquad
 \xi=\begin{cases}v/w&W=U\\1-v/w&W=w-U.\end{cases}
\]

剩余 a 平均只需 \(J=E[a^{-2}/w]\)，\(F_\pm=E[a^{-2}K(\xi_\pm)/w]\)，其中 \(\xi_+=v/w\)。令 \(M_{-2}=E[a^{-2}]\)。有
\[
 J=M_{-2}{}_2F_1(1,2h-2;3h-2;r),
 \quad r(1-r)\partial_r F_\pm=
 (r+\lambda_\pm)F_\pm+\eta_\pm J,
\]
\[
 (\lambda_+,\eta_+)=(h-2,1-h),\qquad
 (\lambda_-,\eta_-)=(1-h,h-1).
\]
第二式由 \( \xi(1-\xi)K'=(\xi+1-h)K+h-1\) 推出。原点常规解由系数递推给定。\(F_+\) 还须加
\[
 \Gamma(h)\Gamma(2-h)
 \frac{\mathrm B(2h-2,2h-2)}{\mathrm B(2h,h)}
 r^{h-2}(1-r)^{1-h}.
\]
此项来自 \(K(1-x)\) 的非整数分支。\(F_-\) 取原点正则解。

更高幂用 \(a=(1-w)/r\) 和
\(E[a^{-2}/w^{m+1}]=(1+(r/m)\partial_r)E[a^{-2}/w^m]\) 约化。若 \(F_{\pm,j}\) 将 \(a^{-2}\) 改成 \(a^j\)，则在 a 上积分分部给
\[
 (3h+j-1-L_\pm)F_{\pm,j}
 =(2h+j-1)F_{\pm,j-1}+T_\pm E[a^j/w],
\quad (L_+,T_+)=(2-h,h-1),\quad (L_-,T_-)=(h-1,1-h).
\]
[v 系统](../src/v20rec_two_kernel.py)先对 \(1/(1-(1-t)v)\) 用一次 \(k=1\) 变换，再进入上述 t 和 X 系统。全部初值由 Gamma 函数和收敛级数给定。

## 延拓、数值与复算

首先在实 h 足够大处逐项推导，再对 h 作亚纯延拓。固定内角时，普通三体投影保留的标量积分最多是 \(w,s,u,t,X\) 五个。C 矩多一个 z。最后四形若用两方向核，先积掉 \(b'\) 和方位，保留 \(a,v,t,X\) 及可选的 z，另有至多一个 \(1/(h-1)\)。\(K\) 在自变量趋近 1 时可用两支连接公式，两个系数在 \(h=1\) 附近均正则。每个端点经单项式化后，每个标量积分对固定 h 至多引入一个 Mellin 极点。因此表中从 \(b^{-6}\) 取起足够。这是上界。数值极小的系数未据此改写成符号零。

[Laurent 程序](../src/v20rec_run.py)使用两组圆周节点数、半径和级数阶数 \((20,0.024,84),(28,0.014,120)\)。最后四形把阶数提高到 104、146。每个圆对 \(b^jR(b)\) 作离散平均来抽取 \(b^{-j}\) 项。逐角逐色逐形的两圆最大 \(|x-y|/(1+|y|)\) 为 \(4.44\times10^{-14}\) 以内。程序取 acb 中点，未给出严格截断误差。不同分表之间可以抵消，逐形缩放差不能直接当作总和的相对误差。

独立检查覆盖 \(z=0.1,0.5,0.9\) 与 C 矩。C 矩的参考积分改在 \(Q-p_1\) 静系取角变量 u，令 \(D_*=1-y+yu,\ x=tD_*,\ z=u/D_*\)。外层测度变为
\[
 (ty)^{2h}(1-y)^{3h-1}(1-t)^{2h-1}
 D_*[u(1-u)]^{h-1}\,dt\,dy\,du ,
\]
另乘原公共常数和 \(6z(1-z)\)。

* 在 \(h=3.37\) 由原始分子重建四矢量，64 阶求积与系统解的最大相对差在[前 11 形及四个重合行](../results/v20rec_check.json)、[七个三腿混合形](../results/v20rec_check13.json)、[三个嵌套形](../results/v20rec_check_joint.json) 分别为 \(6.49\times10^{-12}\)、\(5.22\times10^{-11}\)、\(2.45\times10^{-14}\) 以内。独立求积最初在固定角测度少乘了 \(1-y\)，核验时也发现三腿矩递推的 Beta 比错移一位、残余方位维数少了一维。这三处均已修正并重算。
* 最后四形在 \(h=4.37\) 用[独立分层求积](../results/v20rec_check_two.json)。球面双分母 128 阶相对差不超过 \(1.28\times10^{-11}\)，角约化后其余变量 64 阶不超过 \(8.78\times10^{-14}\)。另在 \(h=7.37,\ y=0.39,\ t=0.5,\ z=0.63\) 直接把[原始分子代入四矢量](../results/v20rec_raw_two.json)，17 阶最大相对差 \(6.71\times10^{-9}\) 以内。正维检查独立核验变换和系数，不直接验证 Laurent 常数的绝对误差。

从项目根目录把 build/lib 与 src 放入 PYTHONPATH，OPENBLAS_NUM_THREADS 设为 1，依次执行

~~~text
python src/v20rec_exact.py
python src/v20rec_joint.py
python src/v20rec_two.py
python src/v20rec_run.py plain mixed5 mixed13 joint two already_in_v18
python src/v20rec_sum.py
python src/v20rec_check.py
python src/v20rec_check13.py
python src/v20rec_check_joint.py
python src/v20rec_check_two.py
python src/v20rec_raw_two.py
python tests/v20rec_test.py
~~~
