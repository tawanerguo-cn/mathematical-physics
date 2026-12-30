# 背对背裸 RV 的双对共线积分

沿用 [原始法扇的圈链](../src/v20backr3_source.py)，取斜率 \(m=3\) 且两对分别共线的全部 759 个区域。按测量腿的定向和圈传播子分成 40 组。其余三体共线区域记为 T，需与这里的 D 项相加才能给出物理结果。

## 变量与归一化

令 \(\xi=(1-z)/z,\ H=z^3E,\ b=-\epsilon,\ h=b\delta\)。在原始测量腿标号下统一乘 \((s_{12}s_{13})^h\)。D 区域先重排各腿，使六个不变量为
\[
 (s_{01},s_{02},s_{03},s_{12},s_{13},s_{23})
 =(1,x,tq,ta,y,xy+t(D+E'-1)+t^2aq),
 \qquad D=xa=U^2,\quad E'=yq=(U-e)^2,\quad e^2=1 .
\]
这里 \(E'\) 是横向变量。若测量腿未交换，去掉 \(t^h\) 后调节量为 \((ay)^h\)，若已交换则为 \((xq)^h\)。记交换位为 \(\sigma=0,1\)，取 \(\omega=2\sigma-1\)。

在 \(\int d\xi\,\xi^\nu H\) 的极点 \(\nu=-1-n-3b-h\) 上，令 \(\Sigma=\sum s_{ij}\)，按原始圈迹逐项计算
\[
 \frac{e^{-3\gamma b}\cos(\pi b)}{2(1+b)\Gamma(1+b)}
 \int\frac{dx}{x}\frac{dy}{y}\frac{d^{2+2b}U}{\pi^{1+b}}\,
 \Sigma^{-3+n-2b+h}\,
 x^{\omega h}y^{-\omega h}D^{(1-\sigma)h}{E'}^{\sigma h}.
\]
该式还须乘各项的树分母、相空间分子与圈积分。表中保留 \(\xi^{n+3b+h}\) 的乘子，暂不展开指数。圈迹本身已经包括颜色和物理权重。

## 圈积分和角积分

活跃链归一为 \(A=(0,6)\) 或 \((0,2,6)\)。活跃参数为 \(\beta_i\)，固定 \(\sum_A\beta_i=1\)，非活跃参数重标为 \(t\,u_g\)。设原圈幂为 \(K_0-b\)，原传播子数为 \(N\)，参数分子为 \(\prod\alpha_i^{m_i}\)。则射影因子为
\[
 (1+t\sum_g u_g)^{2K_0-2b-N-\sum_i m_i}.
\]
令 \(s=\beta_6+\beta_2/(1+x)\)，缺少中间顶点时设 \(\beta_2=0\)。把圈二次型 \(\mathcal F\) 除以 \(t\) 后，常数项是
\[
 F_0=a\beta_0\beta_6+(1+x)\sum_g u_g c_g
 \begin{cases}
 s&g=1,8,9,\\
 1-s&g=7,14,15 .
 \end{cases}
\]
其中 \(c_{1,7}=1,\ c_{8,14}=y,\ c_{9,15}=1+y\)。这个分类来自逐个展开掩码异或给出的弦质量。对原整数次幂 \(n_0=-2,-1,0\) 只需展开至 \(t^{n-n_0}\)。每取 \(j\) 个圈修正因子，乘 \((-1)^j/j!\)，并将 \(K_0\) 提高 \(j\)。

设展开后 \(u_g\) 的幂加一为 \(r_g\)，\(K=K_0+j-\sum_g r_g\)。正半轴积分留下
\[
 \Gamma(K-b)(a\beta_0\beta_6)^{-K+b}
 \prod_g\frac{\Gamma(r_g)}{[(1+x)c_g]^{r_g}}\ s^{-L}(1-s)^{-R}.
\]
\(L,R\) 分别为两类 \(r_g\) 的和。横向角积分用
\[
 \int \frac{d^{2+2b}U}{\pi^{1+b}} D^\rho{E'}^\tau
 =\frac{\Gamma(1+b+\rho)\Gamma(1+b+\tau)\Gamma(-1-b-\rho-\tau)}
 {\Gamma(-\rho)\Gamma(-\tau)\Gamma(2+2b+\rho+\tau)} ,
\]
其中 \(\rho\in\mathbb Z+b+(1-\sigma)h,\ \tau\in\mathbb Z+\sigma h\)。因而 \(\sigma=0\) 且 \(\tau\ge0\) 的项为零。后续 Taylor 因子不会降低 \({E'}\) 幂，故这一筛选也可在圈展开之前进行。\(y\) 的积分为普通 Beta 函数，其参数小数部分为 \(-\omega h,\ 2b+(\omega-1)h\)。

## 有序 Beta 积分

若 \(A=(0,6)\) 或 \(L=R=0\)，余下的积分直接分离。其余情形对 \(s^{-L}(1-s)^{-R}\) 作部分分式。对 \(s^{-u},\ u>0\)，三个活跃参数的幂加一记为 \(a_0+b,f,d_0+b\)，其中 \(f>0\) 为整数。\(x\) 的测度记为
\[
 x^{i+\lambda}(1+x)^{-i-j-\lambda-\mu}\frac{dx}{x},
 \qquad \lambda=-b+\omega h,\qquad \mu=3b-(1+\omega)h.
\]
对 \((1-s)^{-u}\) 取 \(x\mapsto1/x\)，并同时交换 \(a_0,d_0\) 与 \(i+\lambda,j+\mu\)。

设 \(r=\beta_6/(\beta_6+\beta_2)\)。对 \(\beta_6+\beta_2\) 积分后得到
\(\mathrm B(a_0+b,d_0+b+f-u)\)。将 \((1-r)^{f-1}\) 作二项展开，每个 \(r^\ell\) 项取 \(C=d_0+b+\ell\)，代换 \(w=xr/(1+xr)\)、\(z'=x/(1+x)\)。余量为
\[
 J(P,Q,C,D_0)=\int_{0<w<z'<1}
 {z'}^{P-1}(1-z')^{Q-1}w^{C-1}(1-w)^{D_0-1}\,dw\,dz',
\quad P=i+\lambda-C,\quad Q=j+\mu+C-u,\quad D_0=u-C .
\]
以 \(B_*=\mathrm B(P+C,Q+D_0)\) 表示对角边界。分部积分给出
\[
\begin{aligned}
(P+Q)J(P+1,Q)&=P J+B_*,&
(P+Q)J(P,Q+1)&=Q J-B_*,\\
(C+D_0)J(C,D_0+1)&=D_0 J+B_*.
\end{aligned}
\]
式中省略未变参数。第三式将 \(C+D_0\) 降为 1，继而
\[
 J(C+1,-C)=\mathrm B(P+C,Q-C)/C-J(C,1-C).
\]
因此只需 \(C=b,\ P=\lambda-b,\ Q=\mu+b\) 的一个标准积分。所有恒等式先在收敛区域建立，再作亚纯延拓。

令 \(A_1=\lambda/b,\ B_1=3-\delta\)。标准积分是
\[
 \frac{\mathrm B(\lambda,\mu+b)}{b}
 \,{}_3F_2(b,b,A_1 b\,;\,1+b,B_1b\,;\,1).
\]
超几何级数第 \(k\ge1\) 项恰为
\[
 \frac{A_1 b^2}{B_1 k^2(1+b/k)}
 \prod_{m=1}^{k-1}\frac{(1+b/m)(1+A_1 b/m)}{1+B_1 b/m}.
\]
由此 \(b^j\) 的系数是权 \(j\) 的有限多重 ζ 值组合。[求和程序](../src/v20backm2_dsum.py)用 shuffle、stuffle 及对偶关系化简。纯 \(\delta\) 极点仅来自 \(y\) 的 Beta 函数和交换后的 \(\Gamma(\mu+b)\)，两处各至多一重。因此可先提取 \(\delta^{-2}\)，再将其余因子逐项展开到 \(\delta^2\)。

## 复算和独立检查

先运行同一项目的 v20backr3_source.py run，再按顺序运行 [树因子](../src/v20backm2_dsource.py)、[圈参数](../src/v20backm2_dloop.py)、[有序积分](../src/v20backm2_dibp.py) 和 [公共因子](../src/v20backm2_dsum.py)。最后一项带参数 save。前三项按几何编号保存检查点。

调节后 T 的指数偏移只有 \(0,2h\)，D 的偏移为 \(h\)。原积分在 \(\delta=0\) 正则，故三项双极残数之比为 \(1:-2:1\)。在 \(H\) 的 \(\log^2\xi\) 上得到
\[
 [\log^2\xi]H_3=-\frac{b^2}{2}[\delta^{-2}]D .
\]
从此系数恢复物理 \(y=1-z\) 时，次幂加上 \((2+3b)\) 倍首幂。[测试](../tests/v20backm2_D.py)将该预言逐颜色与[直接快度计算](../results/v20backrad_high_rvtop3.json)比较，另用原始弦和与未降阶的 Euler 表示检验中间变换。

[D 表](../results/v20backm2_D.json)共 123 个非零系数。[反对称调节表](../results/v20backm2_D_odd.json)取 \(t^h(a/y)^h\) 或 \(t^h(q/x)^h\)，其余约定保持，得 120 项。复算后者时设置环境变量 BACKM2_ODD=1，仅重跑有序积分与公共因子两步，复核前恢复为 0。表项为颜色序号、\(n\)、\(\delta\) 幂、\(b\) 幂和系数。两表均覆盖 \(b^{-5}\) 到 \(b^0\)。[检查结果](../results/v20backm2_D_check.json)记录 2139 次有理恒等式比较、三个直接 Euler 数值比较、56 项双对数精确比较，以及两表全部 23 个非零双极逐项反号的检查。三次数值比较的最大相对差小于 \(10^{-15}\)。

## 中心边界的部分结果

沿用 [中心坐标](../src/v20backr3_center.py) 的 \(z=v_2/v_3\)、\(a=D/z,\ P=a+E',\ S=1+z,\ f=SP-1\)。这一节的 \(z\) 是快度比。对 \(z^\eta\) 取常数项。[C 表](../results/v20backm2_C.json)包含第 0 到 5 组与第 13 到 15 组。[Cx 表](../results/v20backm2_Cx.json)包含第 9 和 10 组。两表合计 169 条共同边，均已乘公共归一化，列为颜色序号、\(n\)、\(b\) 幂、系数，最高保留至 \(b^0\)。纳入物理单对数时，两表都属于要减去的中心项。

前九组的圈二次型归结为 \(u M+v N+u v\)。尺度测度为 \(u^{p-1}v^{q-1}\,du\,dv\)，圈幂为 \(L\)，含 \(\Gamma(L)\) 的积分等于
\[
 M^{q-L}N^{p-L}\Gamma(L-p)\Gamma(L-q)\Gamma(p+q-L).
\]
分数为整数 Beta 权时，可把 \((\alpha z+v)^{j+b}\) 按 \(v\) 直接积完。外角分母 \(f\) 与 \(P\) 用 \(SP-f=1\) 分开。余下用 [正射线递推](../src/v20backm2_Cpush.py) 积分，快度比在最后一步取有限部。

第 4、13、9、10 组用 \(z_{\rm old}=D/(E'z)\)。此时必须保留 \((D/E')^\eta z^{-\eta}\)。若只用新变量取常数项，则在无穷端须加上 \(\log(D/E')\) 乘留数，在零端须减去相应项。这个对数通过角泡积分里 \(D^{d+b+\eta}{E'}^{e-\eta}\) 对 \(\eta\) 的一次导数得到，包括整数 \(e\ge0\) 时逆 Gamma 零点的导数。[前九组补项](../src/v20backm2_Cedge.py)在两端展开。[另外两组](../src/v20backm2_Cx.py)利用 \((a+tP)^{-o}\) 变为 \({E'}^{-o}(z+St)^{-o}\)，再用第 7 组的积分图。零端取 \(t=z\ell\) 的留数，卷积为整数移位的 Beta 函数。

复算依次执行下列命令。先由 v20backr3_center.py 的 run 模式生成共享输入，已有的检查点可复用。

    python src/v20backm2_Cpush.py -2
    python src/v20backm2_Cpush.py 0
    python src/v20backm2_Cpush.py 0 alt
    python src/v20backm2_Cedge.py
    python src/v20backm2_Cx.py 0
    python tests/v20backm2_C.py

[复核记录](../results/v20backm2_C_check.json)包括两张表的独立回加与前九组截断相容性。alt 在含剩余圈轴时允许交换角积分和圈积分的顺序，只有单一顺序的组仍沿用原顺序。独立回加不能代替全中心相消检验。

## 尚未完成的第 11 组

第 11 组中含额外 \(f\) Schwinger 参数的部分尚未闭合。上面的 C、Cx 均不包含它。输入来自 v20backr3_mixed.py 的 split 模式。[试算程序](../src/v20backm2_Cf.py)令原 \(t=vR/(1+v)\)、原 \(w=v(1+t)\)。已有[断点](../results/v20backm2_dp/pent_2_4_2.json)只覆盖负幂集合 \((2,)\)、色 4、到 \(b^{-2}\)，两项分别为 \(-1/3\) 及 \(-65/12-\pi^2/4\)，尚未乘 v20backr3_eval.norm(True)。该断点仅作开发复核。

    python src/v20backm2_Cf.py 2 -2 4
    python src/v20backm2_Cf.py 2 0 4

第一条会识别旧断点。第二条是向有限项推进的入口，尚未跑通。直接递推曾触及 880 MiB 保护，过早合并也会引入多出的分母。现将首轴分块，保留可复算的低阶路径。其余颜色和混合负幂集合 \((0,2),(1,2)\) 的完整线性约化仍待解决。早期 v20backm2_fan、plan、build、factor、gamma 系列只作选面和成本探索，未用于以上结果。
