# 保持次级流的单未分辨抵消

这里固定 \(K=p_3+p_4,\ K^2=u>0,\ Q^2=1\)，令 \(Q\) 表示入射总动量。
研究 \(q_1\bar q_2 Q_3\bar Q_4 g_5\) 中沿初级线辐射的 Abelian 平方 \(P^2\) 与对应的一圈干涉。
末态按此顺序输入，实胶子记为 \(k=p_5\)。剥离 Born、\(a^3 C_F^2 T_F n_f\)，
\(a=\alpha_s/(2\pi)\)。这里取具有两条指定味线的直接平方，不给次级腿加 \(1/2!\)。
同味交换、次级辐射、其他切割及相应的重整化项均另计。
电荷偶的 EEC 将随次级线交换变号的干涉投影为零。
本节数值是每单位 \(du\) 的初级贡献，不能与全积分结果重复相加。

## 1. 极化 Born 张量

记 \(p,\bar p\) 为减除后初级腿，\(a,b=p_3,p_4\) 为次级腿。定义
\[
 A=(p+K)^2,\quad B=(\bar p+K)^2,\quad S=(p+\bar p)^2,\quad
 R=Q^2=A+B+S-u,\quad d=D-2,\quad D=4-2\epsilon .
\]
以下用 \(\mathcal B\) 表示整个四夸克振幅平方，区别于分母 \(B\)。
开 \(K\) 指标的初级流为
\[
 J^{\mu\alpha}=\bar u(p)\left[
 \gamma^\alpha\frac{(\gamma\cdot p)+(\gamma\cdot K)}{A}\gamma^\mu
 -\gamma^\mu\frac{(\gamma\cdot {\bar p})+(\gamma\cdot K)}{B}\gamma^\alpha\right]v(\bar p).
\]
\(H^{\alpha\beta}\) 是对初态矢量流以 \(-g_{\mu\nu}\) 收缩并作末态自旋和的 \(J J^*\)。
两处流均守恒。令 \(n=(a-b)/\sqrt u,\ n^2=-1,\ n\cdot K=0,\ t=n\cdot p,\ v=n\cdot\bar p\)。
用 \({\rm tr}\,1=4\) 及偶数条 gamma 的配对递推得
\[
\begin{split}
 h&=2d\frac{(A+B)^2(AB-Ru)}{A^2B^2}
     +8\left[\frac{(R+u)S+Ru}{AB}-1\right],\\
 H(-g)&=d h,\\
 H(nn)&=h-\frac{8RS}{AB}
 +8d\left(\frac R{A^2}-\frac u{AB}\right)t^2
 -\frac{16[d(R+u)-2u]}{AB}tv
 +8d\left(\frac R{B^2}-\frac u{AB}\right)v^2,\\
 \mathcal B_D&=\frac2u[H(-g)-H(nn)] .
\end{split}
\]
最后一行来自 \({\rm tr}((\gamma\cdot a)\gamma^\alpha(\gamma\cdot b)\gamma^\beta)/u^2\)，
没有平均次级腿的偏振或方向。测试脚本按两种费米子线顺序、各两项传播子分子做 16 个迹，
对一般 \(D,R\) 符号验证以上两个缩并。实核 \(P_D^2\) 使用 abrr_wick 的独立六图张量，
在初态自旋、色和对称因子上采用同一约定。

## 2. 映射与局域天线

在五体点定义 \(P=Q-K=p_1+p_2+k,\ S=P^2,\ x=s_{15}/S,\ y=s_{25}/S,\ r=s_{12}/S=1-x-y\)。
取 \(x,y,r>0\)。
\[
 \bar p=\frac{p_2}{1-x},\qquad p=P-\bar p .
\]
\(2P\cdot p_2=S(1-x)\)，故两腿仍无质量。\(x=0\) 时合并 \(p_1+k\)，
\(y=0\) 时合并 \(p_2+k\)。软极限复原原来的两条腿。
\(K,p_3,p_4,n\) 的每个分量都不变。反变换是
\[
 L=\frac r{1-x},\quad U=\frac y{1-x},\qquad
 p_1=Lp+xU\bar p+k_\perp,\quad
 p_2=(1-x)\bar p,\quad k=Up+xL\bar p-k_\perp,
\]
\[
 k_\perp\cdot p=k_\perp\cdot\bar p=0,\qquad k_\perp^2=-SxLU .
\]
用 \(H(-g)\) 的无质量极限 \(u=0,R=1,A=x,B=y\)，除以
\(2\times 2(D-2)\)，得到确切的 \(D\) 维天线分子
\[
 \mathcal A(x,y;\epsilon)=\frac{2r}{xy}+(1-\epsilon)
 \left(\frac xy+\frac yx\right)-2\epsilon.
\]
局域减除为
\[
 P_D^2 W_5-\frac{2\mathcal A}{S}\mathcal B_D W_4 .
\]
这里 \(W\) 可为包含所有能量对和自关联的光滑 EEC 测试函数，也可为两端消失的权。
若测量仅作用于次级对，\(W_5=W_4\) 连同角度 delta 都严格成立。
单独拿出初级 \(q\bar q\) 对却丢掉 \(qg,\bar qg\) 等测量，一般破坏共线安全性。

- \(x\to0\) 时，\(x\mathcal A\to [1+(1-y)^2]/y-\epsilon y\)，是末态夸克保留 \(1-y\) 动量份额的劈裂核。另一个共线极限交换 \(x,y\)。
- \(x,y\to0\) 时，\(2\mathcal A/S\sim4s_{12}/(s_{15}s_{25})\)。
- 夸克劈裂在母夸克自旋空间对角，软流也乘单位矩阵，因而这两个因子化式逐个 \(K\) 极化分量成立。无需用包容泡代替测量。

可积性可直接在 \(x\le y\) 验证。对其余半域交换初级两腿并换用交换后的映射。
写 \(\rho=x+y,\ \beta=x/\rho\)，则 \(dxdy=\rho\,d\rho\,d\beta\)。
乘 \(Sxy\) 后，实核在 \(\rho=0\) 和 \(\sqrt\beta=0\) 都光滑。
这是因为每个含 \(s_{15}^{-2}\) 或 \(s_{25}^{-2}\) 的 Wick 分子都带同一不变量，
含 \(1/(s_{15}s_{25})\) 的分子至少带一个 \(S\) 的因子。
测试逐项检查四维分子。这些以外的传播子至少为 \(u\)，且 \(1-x\ge1/2\)。
反映射的唯一非多项式横向因子在此角落正比于 \(\rho\sqrt{\beta(1-\beta)r}/(1-x)\)。
乘 \(Sxy\) 后的实核与减除项之差在两条边都为零，故为
\(O(\rho\sqrt\beta)\)。在 \(\rho\to1\) 的另一端只需有界的 \(\sqrt r\)，无需对它求导。
这些界在固定 \(u\) 时可延伸到 \(S\to0\)，因增大的 boost 与横向动量中的 \(\sqrt S\) 抵消。

对光滑角权，把真实三条初级腿与
\(((1-y)p,\bar p,yp)\) 比较，每条四动量相差 \(O(\rho\sqrt\beta)\)。
能量加权的角函数延拓到零能量后为 Lipschitz 函数，严格共线的参考点给同一四体权，
故 \(W_5-W_4=O(\rho\sqrt\beta)\)。
连同 Jacobian，减除后的密度至多为 \(O(\beta^{-1/2})\)，绝对可积。
固定其他非退化变量时，方位角 \(\phi,\phi+\pi\) 成对平均去掉根号的一次项。
原始不分区映射也用于数值对照。对直接测量任意初级夹角的单个 delta，
仍须先作光滑测试或构造对应的测量换元，不能把该证明直接当成逐点 delta 抵消。

## 3. 积分天线与初级一圈

在 \(P\) 静止系先按 \(\bar p\) 方向分解三体相空间，其余两体质量为 \(xS\)，
第二个极角可写为 \(y/(1-x)\)。两次二体公式相乘、除以映射后的二体测度，
得到
\[
 \frac{d\Phi_3(P)}{d\Phi_2(P)}=
 \frac{(4\pi)^\epsilon S^{1-\epsilon}}
      {16\pi^2\Gamma(1-\epsilon)}
 (xyr)^{-\epsilon}\,dx\,dy\ d\omega_\perp ,
 \qquad \int d\omega_\perp=1 .
\]
乘 \(2\mathcal A/S\)、\(g_s^2=8\pi^2 a\) 及
\((\mu^2 e^{\gamma_E}/4\pi)^\epsilon\)，去掉 \(aC_F\) 后，
\[
 \mathcal I=\left(\frac{\mu^2}{S}\right)^\epsilon
 \frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}
 \int_{x,y>0,\;x+y<1}(xyr)^{-\epsilon}\,\mathcal A\,dx\,dy .
\]
从 \(\epsilon<0\) 作 Dirichlet 积分。公共体积为
\(\Gamma(1-\epsilon)^3/\Gamma(3-3\epsilon)\)，括号内三项的均值分别为
\(2(1-\epsilon)(2-3\epsilon)/\epsilon^2,\ -2(1-\epsilon)^2/\epsilon,\ -2\epsilon\)。
故
\[
 \mathcal I=\left(\frac{\mu^2}{S}\right)^\epsilon
  \frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)^2}{\Gamma(3-3\epsilon)}
  \frac{4-12\epsilon+10\epsilon^2-4\epsilon^3}{\epsilon^2}
 =\left(\frac{\mu^2}{S}\right)^\epsilon
 \left(\frac2{\epsilon^2}+\frac3\epsilon+\frac{19}2-\frac{7\pi^2}6+O(\epsilon)\right).
\]
对照 [Gehrmann-De Ridder、Gehrmann、Glover，hep-ph/0505111v3](https://arxiv.org/abs/hep-ph/0505111v3)
印刷页 31 式 (5.2)、(5.5)–(5.7)。这里 \(\mathcal I=2\mathcal A_3^0\) 对应剥 \(C_F\) 而文中剥 \(2C_F\)。
独立积分展开至 \(\epsilon^2\) 与 (5.6) 两倍吻合。
初级端按式 (5.2) 取完整的类时两腿形状因子干涉
\[
 \mathcal V_{\rm FF}(S)=
 \left(\frac{\mu^2}{S}\right)^\epsilon
 \left(-\frac2{\epsilon^2}-\frac3\epsilon-8+\frac{7\pi^2}6+O(\epsilon)\right).
\]
指定初级部分为 \(\mathcal V_{\rm FF}(S)\mathcal B_D+H_{\rm fin}\)，
其中 \(H_{\rm fin}\) 是直接四夸克一圈 Abelian 干涉减去
\([\mathcal V_{\rm FF}(S)+\mathcal V_{\rm FF}(u)]\mathcal B_D\)
的有限值。次级矢量流的两腿顶角完全计入次级部分。采用 abrr_virt.remainder 的
BDK sl 投影和 FDH 转换，在这里不再叠加 Catani 有限项或第二次耦合重整化。
初级部分的固定 \(u\) 匹配给
\[
 [\mathcal V_{\rm FF}(S)+\mathcal I]\mathcal B_D+H_{\rm fin}
 \ \longrightarrow\ \frac32\mathcal B_4+H_{\rm fin}.
\]
式中两个极点逐个偏振、逐个四体点精确为零。包括测度在内的任意共同
\(B_0+\epsilon B_1+\epsilon^2B_2\) 只留下 \(3 B_0/2\)，测试也验证这一点。
未用四维近似代替极点项中的 \(D\) 维 Born。这里不涉及 \(u\) 的分布极点。

## 4. 绝对测度和固定角度

定义 \(E=(1+u-S)/2,\ k_K=\sqrt{E^2-u}\)，取 \(K\) 沿第三轴。
固定 \(u\) 时 \(0<S<(1-\sqrt u)^2\)。整体转动积分消去后
\[
 \frac{d\Phi_4}{\Phi_2}=(16\pi^2)^{-2}du\,d\Pi,\qquad
 d\Pi=2k_K\,dS\,\frac{d\cos\theta}{2}\frac{d\mu}{2}\frac{d\varphi}{2\pi}.
\]
\(\theta\) 为 \(P\) 静止系中 \(p\) 相对第三轴的极角，\(\mu\) 为 \(K\) 静止系中
\(p_3\) 相对 boost 轴的极角余弦，\(\varphi\) 为两平面的相对方位角。
未平均的二体 Born 迹为 4，每多一次 \(g_s^2/(16\pi^2)\) 即多一个 \(a/2\)，所以
\[
 \boxed{\frac{d C_{\rm primary}[W]}{du}=
 \int d\Pi\left[
 \int dx\,dy\,\frac{d\phi}{2\pi}
 \frac{S P_4^2 W_5-2\mathcal A(x,y;0)\mathcal B_4 W_4}{32}
 +\frac{(3\mathcal B_4/2+H_{\rm fin})W_4}{16}\right].}
\]
\(P_4^2\) 下标 4 指四维五体平方，\(\phi\) 是实辐射方位角。
数值用 \(W=1\) 或 \(C=3\sum_{i<j}s_{ij}(1-z_{ij})\)，后者包含所有探测对。
在 \(x\le y\) 扇区做双倍积分取代全域，因初级腿交换使实核不变，
且两个映射在固定 \(x,y\) 上给相同的完整角平均。另用全域单一映射对照。
重要性采样取 \(\cos\theta=\tanh[(2t-1)Y]/v\)，
\(v=k_K/E,\ Y={\rm arctanh}\,v\)，包含相应 Jacobian，平滑 \(AB=E^2-k_K^2\cos^2\theta\)。
没有给 \(x,y\) 设置技术截断。

SS 同击时 \(z_{34}=u/(E^2-k_K^2\mu^2)\)，故需
\(z>4u/(1+u)^2,\ S<S_*=1+u-2\sqrt{u/z}\)。
两个根在次级交换下相等，约掉 \(\mu\) 积分后取正根并乘
\[
 \mu_*=\frac{\sqrt{E^2-u/z}}{k_K},\qquad
 \frac{u}{2z}\frac{u}{2k_K^2\mu_*z^2}.
\]
第一项 \(u/(2z)\) 已含两个次序。令 \(S=S_* t(2-t)\) 去掉根号边缘。
次级方位角在数值主程序中直接采样。
另作低阶归一化检验时取 \(\varphi=\pi/4,3\pi/4\) 两点，
对 \(\cos\varphi\) 的二次多项式精确积分。取
\(u=z[t(2-t)]^3/(1+\sqrt{1-z})^2\)，在 \(u,S,\cos\theta\) 变换后三维各用 36 个
Gauss–Legendre 节点积分 \(\mathcal B_4/16\)。九角对独立 NLO SS 闭式的最大相对差
\(3.38\times10^{-10}\)。这只检验绝对测度和 Born 控制项。

## 5. 数值检验和限制

复算命令

~~~bash
OPENBLAS_NUM_THREADS=1 python tests/test_primary_sub.py
OPENBLAS_NUM_THREADS=1 python src/primary_sub_mc.py
~~~

results/primary_sub.json 保存精确积分展开、CDR 天线、单未分辨压力点及 NLO 对照。
24 个事件与直接 Dirac 自旋求和的最大相对差为
\(1.45\times10^{-15}\)（四体）和 \(1.05\times10^{-14}\)（五体）。
在 \(D=4,6\) 分别测试软、两条共线及两种联合路径。取
\(\rho=h\) 或 \(\beta=h,1-h\) 或同时取两者，
实核与减除项之比减一依次以 \(h,h^{1/2},h^{3/2}\) 收敛。
\(\epsilon=-0.11,-0.5,-1\) 的单纯形积分与 gamma 表示相对差低于 \(2.3\times10^{-15}\)。

失败复现可用测试中的 soft_qg 样例。取 \(u=.089\)，七个立方体变量
\((.363,.592,.367,.234,h,h,.681)\)，开启方位角配对。
\(h=10^{-8}\) 时四舍五入可能令双精度 \(C\) 的减除余项为零。
primary_sub_mp.local_C 在 100 位以独立点积重算，结果
\(3.4906265432678090\)，在 \(h=10^{-18}\) 趋向 \(3.4906264807367469\)。
批量程序仍按双精度运行，没有将高精度补救自动施加于每个点。
早期试验还曾把半区间二次映射的 Jacobian 重复乘 2，导致 Born 控制项翻倍。
正式脚本移除该试验映射，并用全域与独立 Born 闭式交叉核验。

results/primary_sub_mc.json 的每一项含 8 次独立 Sobol scramble，
RR 每次 \(2^{14}\) 点及反向方位角，有限虚图每次 \(2^{11}\) 点。
括号内误差为 scramble 均值的样本标准误，不包括共同振幅、浮点误差及遗漏尖峰的系统偏差。

| \(u\) | 包容 \(dC_{\rm primary}[1]/du\) | \(d C_{\rm primary}[C]/du\) |
|---|---:|---:|
| \(0.05\) | \(-89.339(74)\) | \(16.934(61)\) |
| \(0.075\) | \(-35.370(19)\) | \(-0.0067(130)\) |
| \(0.125\) | \(-9.1740(52)\) | \(-2.0799(62)\) |
| \(0.125\)，全域对照 | \(-9.244(82)\) | \(-2.141(77)\) |

在 \(u=1/512\) 的 SS 九点表中，例如 \(z=1/2\)，
三项 \((RR-\mathrm{sub},3\mathcal B/2,H_{\rm fin})\) 为
\((-6.4263,9.9740,-10.9547)\)，总计每单位 \(du\,dz\) 为 \(-7.407(17)\)。

**适用域限制**　这里给出的局部抵消解决固定 \(u>0\) 的初级辐射。
\(u\to0\) 时上述传播子下界消失，四夸克 Born 也显含 \(1/u\)。
不能把固定正虚度的包容、全 \(C\) 或一般角权直接积分至零虚度，
还需要次级分裂及与初级未分辨区重叠的匹配。单独的有限角 SS 若利用其能量权
及额外变量换元可另行分析，但不能从本节的定 \(u\) 局部界直接推出。
