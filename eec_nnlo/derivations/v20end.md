# 三圈小角接触项的裸劈裂计算

本轮直接从共线劈裂振幅算出了三圈夸克喷注函数中 \(C_F(T_Fn_f)^2\) 的常数，也算出了其余五个非单态颜色的两粒子切口，以及 \(C_F^2T_Fn_f\) 次级夸克线的一部分三、四粒子切口。最高味数的结果与此前从全角积分和单粒子谱反推的值精确一致。尚缺五个投影的有限项，见下文式 (4)。单态沿用[矢量电流单粒子谱](moments_sia.md)的结果。

[逐色全表](../results/v20end.json)含两端全部加号系数、背端接触、正向接触的已算部分与显式余量、常规余项的两个守恒矩及未算切口的 Laurent 系数要求。[程序](../src/v20end.py)按颜色调用，未定参数保留为符号。该表不提供有限角度的普通函数。

## 1　归一化与文献

沿用[端点约定](endpoints.md)。主变量 \(z=(1-\cos\chi)/2\)，密度按 \(dz\) 计，转换自 \(d\cos\chi\) 时绝对 Jacobian 为 2。所有有序对含自关联，权为 \(E_iE_j/Q^2\)。喷注内的 \(x_i\) 是母粒子的能量分数，每个不同末态对合并为 \(2x_i x_j\)。Born 硬系数给出 \((1/2,0)^T\)。电流为无质量矢量流，取 \(F=T_F n_f\)，\(T_F=1/2\)，\(S=(\sum e_i)^2 d^{abc}d^{abc}/(N_c\sum e_i^2)\)。分母默认为 Born 截面。记 \(h=\alpha_s/(4\pi)=a/2\)，全分布按 \(a^3\) 报告，喷注函数按 \(h\) 展开。两端加号均在 \([0,1]\) 上减去对应端点的测试函数值，\(L=\ln(zQ^2/\mu^2)\)。

- [Dixon、Moult、Zhu](https://arxiv.org/abs/1905.01310) 给出小角累积量的演化和两圈边界。[Ebert、Mistlberger、Vita](https://arxiv.org/abs/2012.07859) 的三圈背端喷注函数属于横动量因子化，正向展开仍保留三圈匹配。两套加号和 \(V_1\) 的具体来源及转换见[端点推导](endpoints.md)。
- [He 等](https://arxiv.org/abs/2503.20441v2) 的三阶单粒子包容系数给出 \(H_3^{[0]}\)，第三 Mellin 矩以 \(x^2\) 加权。[已有投影](moments_sia.md)含混合项。只有独立电荷结构 \(S\) 在这一阶只需要硬函数。喷注及演化与外部电荷无关。
- [Lee 等](https://arxiv.org/abs/2606.02714) 的新边界值为 \(N=4,5,6\) 点的两圈量。利用其附件 JetAnomalousDimensions.m 的 \(N=2\) 点数据补入 \(\gamma_{1,qq}^{[2]},\gamma_{1,gq}^{[2]}\)。此处 \(N=2\) 点对应 Mellin 指数 3。对与旧输入重叠的 22 项逐一作符号核对。[全角含带电粒子预测](https://arxiv.org/abs/2512.11950)讨论的强子化接触和 [Mellin 小角预测](https://arxiv.org/abs/2607.09860) 的微分谱均未给出这里缺的微扰常数。微分能流在三阶对累积常数的导数为零，知道三阶小角对数和演化仍允许自由改变常数。

在 \(\mu=Q\) 下，\(H_i^{[r]}=\int x^2\ln^r(x)H_i(x)dx\)，\(J_0=(1,1)\)。正向接触为
\[
 V_{0,3}=\frac{J_0 H_3^{[0]}}{8}
 +\frac18\sum_{m=1}^2\sum_{r=0}^m
 \frac{2^r}{r!}J_m^{(r)}(0)H_{3-m}^{[r]}+\frac{J_{3q}(0)}{16}. \tag{1}
\]
取总率归一化时逐阶相除，含 \(V_{0,0}=V_{1,0}=1/2\)。任意 \(L_R=\ln(\mu^2/Q^2)\) 下，对已选分母的每个三阶系数加上 \(\beta_0 L_R\) 倍二阶量和 \((\beta_0^2 L_R^2+\beta_1 L_R)/4\) 倍一阶量。

## 2　如何隔离未算的积分

设 \(h_0\) 已吸收 \(\overline{\rm MS}\) 维数因子，\(d=4-2\epsilon\)。定义行向量 \(K_n\) 及其按喷注内实粒子数 \(m\) 分开的切口 \(K_{n;m}\)，
\[
 z\frac{dJ^{\rm bare}}{dz}=\sum_{n\ge1} h_0^n e^{-n\epsilon L}K_n(\epsilon),
 \qquad B_n=-\frac{K_n}{n\epsilon},\qquad K_n=\sum_{m=2}^{n+1} K_{n;m}.
\]
整体质量的齐次性给出指数。积分到指定角度后系数为 \(e^{-n\epsilon L}B_n\)。自关联与纯虚项在裸喷注中无尺度，树级为 \(J_0\)。单粒子能谱满足 \(D=ZH\)，故累积喷注重整化要右乘同一个末态 \(Z\)。与裸 \(B_n\) 配对时母能量使矩变为 \(N=3-2n\epsilon\)。记 \(Z_{i|n}=Z_i(3-2n\epsilon)\)，\(\gamma_i(N)=-\int_0^1 x^{N-1}P_i(x)dx\)，
\[
 i\epsilon Z_i=\gamma_{i-1}+
 \sum_{k=1}^{i-1} Z_k(\gamma_{i-1-k}-k\beta_{i-1-k}\mathbf1).
\]
耦合替换 \(h_0=h-\beta_0h^2/\epsilon+
 h^3(\beta_0^2/\epsilon^2-\beta_1/(2\epsilon))\)。略去标量乘单位矩阵时的单位阵，令
\[
\begin{aligned}
 R_{12}&=Z_{1|1}-\beta_0/\epsilon,\\
 R_{13}&=Z_{2|1}-\beta_0 Z_{1|1}/\epsilon+
 \beta_0^2/\epsilon^2-\beta_1/(2\epsilon),\\
 R_{23}&=Z_{1|2}-2\beta_0/\epsilon .
\end{aligned}
\]
以 \(\mathcal P_q=(1,0)^T\) 选夸克列。两圈已知 \(J_2(0)\)，三圈只利用有限性，
\[
\begin{aligned}
 [K_2]_{\le1}&=[2\epsilon(J_0Z_2+B_1R_{12}-J_2(0))]_{\le1},\\
 [K_{3q}]_{\le0}&=[3\epsilon(J_0Z_3+B_1R_{13}+B_2R_{23})\mathcal P_q]_{\le0}.
\end{aligned}\tag{2}
\]
方括号保存 Laurent 展开的指定阶。三圈有限部需要 \(\gamma_0\) 至第三导数和 \(\gamma_1\) 至第二导数。由此可求出未算切口必须提供的极点和常数。[重整化程序](../src/v20end_match.py)把每个 \(B_n\) 的指数放回，验证了 \(J_1(L),J_2(L)\) 及 \(J_{3q}(L)-J_{3q}(0)\) 与直接演化一致。式 (2) 约束缺项，不能充当相应切口已积分的证明。

令 \(T_2=[K_2]_{\le1}+\epsilon^2[\epsilon^2]K_{2;2}\)。已知部分
\[
 J_*=[\epsilon^0]\left(B_1R_{13}-\frac{T_2}{2\epsilon}R_{23}\right)\mathcal P_q
 -\frac13[\epsilon]K_{3q;2}.
\]
其中两粒子切口下一节直接计算。令
\[
\begin{aligned}
 U={}&[\epsilon](K_{3q;3}+K_{3q;4})
 +(\tfrac{25}4 C_F-11C_A+4F)[\epsilon^2]K_{2q;3}
 -\tfrac74 C_F[\epsilon^2]K_{2g;3},\\
 J_{3q}(0)={}&J_*-U/3 . \tag{3}
\end{aligned}
\]
[第一张表](../results/v20end_match.json)给出 \(J_*\) 和式 (2) 的逐色要求。下文还直接求出 \(U\) 内的 \(C_F F^2\) 及部分 \(C_F^2 F,C_F C_A F\) 项。用 \(A=[\epsilon^2]K_{2q;3}^{\,C_F F}\)、\(B=[\epsilon]K_{3q;3}^{\,C_F F^2}\)、\(D=[\epsilon]K_{3q;\mathrm{sec,\;PS(R+V)+SS(V)}}^{\,C_F^2 F}\) 表示去色结果，最终接口采用
\[
 U_{\rm calc}= C_FF\big[(\tfrac{25}4 C_F-11 C_A+4F)A+FB+C_FD\big],
 \qquad W=U-U_{\rm calc},\qquad
 V_{0,3}=V_{\rm hard+mixed}+\frac{J_*}{16}-\frac{U_{\rm calc}}{48}-\frac{W}{48}.\tag{4}
\]
故仅剩五色 \(W\)。\(W\) 的首项要同时覆盖三粒子一圈、四粒子树，并去掉本文已算切口。第二、三项还需要两圈三粒子树的 \(\epsilon^2\) 系数。全角积分路线可独立固定每色 \(W\)。具体地 \(R\) 是开角密度减去两端普通奇异函数，\(\mu_0=\int R\)，则 \(W=48(\mu_0-\mu_0|_{W=0})\)，其中 \(\mu_0|_{W=0}\) 表示线性表达式的截距。程序不会把它用作物理矩。

## 3　时间样两粒子切口

取 [Guan 等](https://arxiv.org/abs/2408.03019) 时间样 \(q\to qg\) 两种螺旋度的标量因子 \(S_\pm\)，按 \(\alpha_s/\pi\) 展开，夸克能量分数为 \(x\)。[读取程序](../src/v20end_import.py)只解析白名单算术，校验附件 SHA-256。先检验一圈至 \(\epsilon^4\)、两圈至 \(\epsilon^2\) 的尺度对数与相位满足 \(\exp[\ell\epsilon(i\pi-\ln(s_{13}/\mu^2))]\) 乘实系数，随后把对数置零，保留时间样相位。

外部螺旋度按四维定义。恢复 CDR 可在横向空间把唯一非零横向动量方向记为 \(k\)。无质量费米线的横向 Dirac 结构只需 \(k^i\mathbf1\) 和 \([\gamma_\perp^i,\not k_\perp]/2\)。更多反对称指标无独立向量可收缩。取 \(k\) 为第一方向，纵向振幅正比于 \(S_++xS_-\)，每个法向振幅正比于 \(S_+-xS_-\)。法向维数为 \(1-2\epsilon\)，故修正后的双线性为
\[
 T(b,c)=\operatorname{Re}\big[b_+c_+^*+x^2 b_-c_-^*
  -\epsilon(b_+-xb_-)(c_+-xc_-)^*\big].
\]
树级恢复 \(1+x^2-\epsilon(1-x)^2\)。\(h_0^n\) 的系数为
\[
 K_{nq;2}=\frac{4^n C_F e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}
 \int_0^1dx\,x[x(1-x)]^{-(n+1)\epsilon}
 \sum_{l=0}^{n-1}T(S^{(l)},S^{(n-1-l)}).
\]
能量测量和两体相空间提供 \(4h_0 C_F x[x(1-x)]^{-2\epsilon}\)。每多一圈出现 \(4h_0 [x(1-x)]^{-\epsilon}\)。[计算程序](../src/v20end_pair.py)将对数和 GPL 相乘后用 shuffle 展开，按分部积分递推 \(\int_0^1 x^pG_w(x)dx\)。合并后 \(p\ge0\)，权不超过 5。[切口结果](../results/v20end_pair.json)分开存储 \(2\operatorname{Re}(\mathrm{Sp}^{(2)}\mathrm{Sp}^{(0)*})\) 和 \(|\mathrm{Sp}^{(1)}|^2\)，各自从 \(3C_F C_A^2/\epsilon^4\) 开始。两者相加所得
\[
 K_{3q;2}=\frac{6C_F C_A^2}{\epsilon^4}
 +\frac{(359/6)C_F C_A^2+10 C_F^2 C_A+2 C_F C_A F}{\epsilon^3}
 +O(\epsilon^{-2}).
\]
表中保留至 \(\epsilon^1\)。若直接使用四维极化和，两个切口各在三阶极点就会错过 \(-C_FC_A^2/3\)。

胶子两圈的 \(g\to q\bar q\) 一圈标量因子两种螺旋度相等，直接乘 CDR 树核 \(2F x(1-x)[x^2+(1-x)^2-\epsilon]/(1-\epsilon)\)。\(g\to gg\) 令 \(y=1-x\)，附件顺序的四个因子满足 \(S_2=S_3,\ R=S_1-S_2=-xyS_4\)。将圆偏振转为线偏振，三个指标全部平行 \(k\) 的分量各有一份，两个正交指标相同的分量各有 \(1-2\epsilon\) 份，再除以母偏振平均的 \(1-\epsilon\)。含干涉 2 和同粒子 \(1/2\) 后得到
\(C_A[(1+x^4+y^4)S_2+(1-2\epsilon xy)R/(1-\epsilon)]\)，两式均取实部并乘 \(16 e^{\gamma_E\epsilon}[xy]^{-3\epsilon}/\Gamma(1-\epsilon)\)。三粒子树不含 \(F^2\)，两粒子 \(K_{2g}^{F^2}\) 独自产生式 (2) 从 \(\epsilon^{-1}\) 到 \(\epsilon^1\) 的三个系数。

[直接数值检验](../src/v20end_check.py)按较短半区在 \(x\) 或 \(1-x\) 作 Taylor–对数展开，在 \(1/2\) 三角连接。两螺旋度先逐点按平行和正交极化收缩，再用两段 Gauss–Legendre 求积。五组形式颜色投影满秩，两个切口的六个 Laurent 系数共 60 项，62 点每半区相对 \(1+|\text{精确值}|\) 的最大差为 \(9.42\times10^{-15}\)。[记录](../results/v20end_check.json)检验积分和化简，振幅输入及极化分解是共享的。

## 4　实测三体劈裂和最高味数

此处说明[三体积分程序](../src/v20end_barnes.py)如何不经过全角曲线得到接触项。取 \(H=1-\epsilon\)，末态 \(1,2\) 为次级夸克对，\(3\) 为初级夸克。设
\[
 x_1=Yr,\quad x_2=Y(1-r),\quad x_3=t=1-Y,\quad
 X=s_{12}/s,\quad V=s_{13}/s,\quad s=s_{123}.
\]
[Catani、Grazzini 式 (57)](https://arxiv.org/pdf/hep-ph/9908523#page=14) 的两倍去色核为
\[
 P=-\frac{(2r-2V-X)^2}{X^2}+
 \frac{4t/Y+Y(2r-1)^2+(1-2\epsilon)(Y-X)}{X}.
\]
含同味树的直接部分按味数求和，同味交换另有颜色。在 \(n=2,3\) 上分别计算
\[
 {\cal K}_n=\frac{4e^{2\gamma_E\epsilon}}{\Gamma(2H)}
 \int_0^1dY\,dr\,Y(x_1x_2x_3)^{-\epsilon}
 \left\langle P\,X^{-(n-2)\epsilon}
 \sum_{i<j} x_ix_j\left(\frac{s_{ij}/s}{x_ix_j}\right)^{n\epsilon}\right\rangle .
\]
因子 4 来自 \(a^2=4h^2\)，有序测量的 2 与 \(P\) 的一半抵消。质量积分 \(ds/s^{1+n\epsilon}\) 在固定夹角给出测量中的分数幂。两张量横向投影的平均可由[共线形状](v9triple.md)中的高斯矩给出，
\[
 \langle X^u V^v\rangle=
 Y^u(1-x_2)^v\frac{(H)_u(H)_v}{(2H)_{u+v}}
 {}_2F_1(-u,-v;H;R),\qquad R=\frac{t(1-r)}{1-x_2}.
\]
取初始收敛域后作亚纯延拓。展开 \(P\) 的单项式 \(c_{ijpl}X^iV^jY^p r^l\)，两种测量中的 \(2H+u+v=2+i+j\)。\(i=-2,j=0\) 的单项是无尺度投影，按维数正规化为零。对 PS 可先将未测边的幂视作独立变量，应用下式再延拓，剩余 Barnes 函数在一般 \(\epsilon\) 下没有补偿该零点的极点。

SS 测量取 \(u=i+2\epsilon,v=j\)，Gauss 级数在 \(j\) 终止。设级数下标为 \(a\)，再把 \([r+t(1-r)]^{j-a}\) 按 \(t(1-r)\) 的幂 \(b\) 展开。余下两个 Beta 积分为
\[
 B(H+a+b,4-2n\epsilon+i+p)\,
 B(2-(n+1)\epsilon+l+j-a-b,2-(n+1)\epsilon+a+b).
\]

两个等价 PS 配对取 \(u=i-(n-2)\epsilon,v=j+n\epsilon\)。用 Pfaff 变换把 Gauss 自变量换为 \(-t(1-r)/r\)，剩余变量分离。定义
\[
 a=-j-n\epsilon,\quad b=1+i-(n-1)\epsilon,\quad
 c=2-(n+1)\epsilon,\quad d=2+j-\epsilon,\quad
 g=a+b+c+d,\quad \beta=g-c.
\]
此处 \(a\) 仅为积分参数。每个单项给出
\[
 \frac{8c_{ijpl} e^{2\gamma_E\epsilon}\Gamma(H+j+n\epsilon)\Gamma(\beta+p)}
 {\Gamma(H)\Gamma(2+i+j)\Gamma(a)\Gamma(d+l+H)}
 \int_{\cal C}\frac{ds}{2\pi i}\,
 \underbrace{\frac{\Gamma(a+s)\Gamma(b+s)\Gamma(c+s)\Gamma(d-s)\Gamma(-s)}
 {\Gamma(g+s)}}_{\mathcal B_{ij}(s)}
 \frac{(d-s)_l}{(g+s)_p}.
\]
轮廓分开左右极点，公式从相应收敛域解析延拓。最后的有理函数至多线性增长、至多在 \(-g\) 有一个简单极点。Barnes 第二引理给出
\[
 \Xi_{ij}=\int\mathcal B_{ij}\frac{ds}{2\pi i}=
 \frac{\prod_{u\in\{a,b,c\}}\Gamma(u)\Gamma(u+d)}
 {\Gamma(a+b+d)\Gamma(a+c+d)\Gamma(b+c+d)}.
\]
简单极点用 \((\mathcal B_{ij}-\mathcal B_{i+1,j})/(g-b)=\mathcal B_{ij}/(g+s)\) 消去。一次矩 \(\sigma_{ij}=\int s\mathcal B_{ij}ds/(2\pi i)\) 满足
\[
 \sigma_{i+1,j}=\sigma_{ij}+b\,\Xi_{ij}-g\,\Xi_{i+1,j},\qquad
 \sigma_{i,j+1}=-\sigma_{ij}+d\,\Xi_{ij}-(a-1)\,\Xi_{i,j+1}.
\]

于是仅剩 \(\sigma_{-1,0}\)。向右闭合，\(s=0\) 的极点被 \(s\) 去掉。两组极点 \(s=m\) 与 \(s=m-\epsilon\) 可从 \(m=1\) 同时开始，第二组首项为零。写 \(G=3n+1\)，
\[
\begin{aligned}
 R(m)&=\frac{(m-1+\epsilon)(m-(n+1)\epsilon)(m+1-(n+1)\epsilon)}{(m-G\epsilon)_4},\\
 T(m)&=\frac{\Gamma(m-n\epsilon)\Gamma(m-(n-1)\epsilon)\Gamma(m-(n+1)\epsilon)}
 {\Gamma(m)\Gamma(m+\epsilon)\Gamma(m-G\epsilon)},\\
 \sigma_{-1,0}&=-\frac{\pi}{\sin\pi\epsilon}
   \sum_{m\ge1}\{R(m)T(m)-R(m-\epsilon)T(m-\epsilon)\}.
\end{aligned}
\]
分子分母三项的平移量之和相等，\(T=1+D\epsilon^2\psi'(m)+O(\epsilon^3)\)，
\(2D=n^2+(n-1)^2+(n+1)^2-1-G^2\)。用四个移动极点 \(m=G\epsilon-j,\;j=0,\ldots,3\) 部分分式。至二阶仅需普通 zeta 和、\(\sum_{m\ge1}(m+j)^{-p}\sum_{k\ge m}k^{-q}\) 的 \((p,q)=(1,3),(2,2)\)。\(j=0\) 分别为 \(5\zeta_4/4,7\zeta_4/4\)，移动正整数格点时补回有限段即可。[独立轮廓求积](../src/v20end_barnes_check.py)直接在 \(\Re s=1/2\) 上对原 Gamma 核和前两阶导数积分，两组 \(n\) 的六个系数最大绝对差 \(1.41\times10^{-14}\)。这个检验发现并修正了先前移动极点的平移符号及尾和中漏掉的有限段。

两圈 \(K_{2q}^{C_F F}=\mathcal K_2\)，三圈 \(K_{3q}^{C_F F^2}=(-4\rho\,\pi\epsilon\cot(\pi\epsilon)/\epsilon)\mathcal K_3\)，其中 \(\rho=2H e^{\gamma_E\epsilon}\Gamma(H)/[(3-2\epsilon)\Gamma(2H)]\)。时间样泡和切口方向见[硬矩计算](moments_hard.md)。[直接积分结果](../results/v20end_barnes.json)给出
\[
\begin{aligned}
 A&=-\frac{4764073589}{3240000}+\frac{121991\pi^2}{1800}-\frac{2528} {45}\zeta_3,\\
 B&=\frac{6417865123}{1215000}-\frac{34139\pi^2}{150}+\frac{43048}{45}\zeta_3,\\
 [U]_{C_F F^2}&=B+4A=-\frac{1456490521}{2430000}+\frac{9787\pi^2}{225}+\frac{32936}{45}\zeta_3,\\
 [J_{3q}(0)]_{C_F F^2}&=-\frac{2203815863}{7290000}+\frac{19738\pi^2}{2025}-\frac{3832}{27}\zeta_3.
\end{aligned}
\]
由式 (1) 得
\[
 [V_{0,3}]_{C_F F^2}=\frac{7738451}{1215000}+\frac{2257\pi^2}{16200}-\frac{742} {45}\zeta_3 .
\]
这里喷注常数的计算没有用全角守恒矩。与以往[全角结果](moments_v0.md)对比时，共用基本 QCD 振幅、单粒子硬函数和低阶演化定义，角测量积分和端点提取路径不同。

## 5　\(C_F^2F\) 次级 Abelian 辐射

在三圈 \(\mathcal K_3\) 中将时间样泡换成[次级矢量流](abvp.md)相对修正 \(2r_V\)，得到全部次级顶点虚图。双极点要求 \(\mathcal K_3\) 展到 \(\epsilon^3\)。PS 实辐射只需次级静系的单点能流张量。记 \(M=3-2\epsilon\)、树级 \(G_T=M(I-nn^T)/(M-1)\)。虚实合并后的单点张量按 \(a C_F\) 记为
\((r_R+r_V-B_L)G_T+B_L I\)。\(B_L\) 可从纵向投影直接计算。

具体地，令次级三体分数为 \(y_i\)，\(s_i=1-y_i\)，\(w=s_3\)，3 为胶子。对[树级电流](polar_tree.md)以 \(n_i=2p_i/y_i-q\) 收缩。夸克、反夸克两项的纵向分量各为 \(2M w/y_i^2\)，胶子为 \(4M w/(H y_3^2)\)。这是因为 \(p_1,p_2\) 的缩并分别给出 \(\pm(\gamma^\lambda-2p_i^\lambda\not p_3/s_{i3})\)，相应的对角迹为 \(2(d-2)w\)，胶子动量由流守恒得到，平方迹为 \(8w\)。乘 \(y_i/2\) 作能量求和，得到
\[
 B_L=\frac{M e^{\gamma_E\epsilon}}{\Gamma(H)}
 \left[2B(H,H+1)B(H,2H)+\frac{2}{H}B(H,H)B(2H-1,H+1)\right]
 =\frac92+\frac{93}4\epsilon+O(\epsilon^2).
\]
以 \(I\) 替换横向张量时，先固定 \(X,Y\) 对次级方向平均。\(u=X/Y\)，\(\langle(2r-1)^2\rangle=1/M\)，\(\langle(2r-2V-X)^2\rangle=[(1+t)^2u^2+4tu(1-u)]/M\)。故第 4 节的核换成
\[
 P_I=\frac{4t}{YX}(1-1/M)+(Y/X-1)(1-2\epsilon+1/M).
\]
用同一 Barnes 积分，得 \(\mathcal K_{3,I}^{PS}-\mathcal K_{3}^{PS}=-13\epsilon/4+O(\epsilon^2)\)。两者的极点和常数必须一致。首次角平均错用了横向余弦平方的维数，导致极点不合。换成 \(1/(2H)\) 后恢复一致，且 \(-[\epsilon]\,2 B_L(\mathcal K_{3,I}^{PS}-\mathcal K_{3}^{PS})/48=39/64\)，独立复现[纵横差的正向接触](longps_delta.md)。

最终用于式 (4) 的裸切口为
\[
 2(r_R+r_V)\mathcal K_{3}^{PS}+2B_L(\mathcal K_{3,I}^{PS}-\mathcal K_{3}^{PS})
 +2r_V\mathcal K_3^{SS}.
\]
它还留有 \(-28/(15\epsilon^3)\) 的首极。这一部分未包含 SS 实辐射、初级修正和相同颜色下的其它干涉，不能当作红外有限项。尤其不可再把旧版[次级完整子类](ab_secondary.md)直接叠加到式 (4)，两者包含重叠切口。

## 6　复算

在本项目根目录中设置环境即可离线运行。输入 [v20end_input.json](../data/v20end_input.json) 含降阶后的振幅、有用的新增矩及四份附件的散列。需要重新导入公开附件时，可运行 python src/v20end_import.py 或顺序传入 2408.03019、2606.02714 的本地源码压缩包路径。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20end_pair.py
python src/v20end_check.py
python src/v20end_match.py
python src/v20end_barnes.py
python src/v20end_barnes_check.py
python src/v20end.py
python tests/v20end_test.py -v
~~~

~~~python
from v20end import terms, action, from_regular_integral
print(terms('Fff')['v0'])
print(terms('FFf')['v0'])   # 含尚待计算的 -W_FFf/48
print(action('FAf',[1,-1])) # 1-z，守恒矩已用作输入
~~~

[测试](../tests/v20end_test.py)还覆盖任意符号尺度、两套归一化、未定量的反解、颜色投影秩及上文两种数值路线。守恒约束用于定义 \(\mu_0,\mu_1\)，不计作独立物理检验。
