# 三体非单态双虚项的 CDR Laurent 系数及积分反项核对

## 计算对象

沿用[统一约定](conventions.md)、[三体带测量 IBP](ibp_pp.md)和[最高两阶极点](ibp_poles.md)。本页先求 UV 重整后的
\[
 2\operatorname{Re}\langle\mathcal M_3^{(0)}|\mathcal M_3^{(2)}\rangle
 +\langle\mathcal M_3^{(1)}|\mathcal M_3^{(1)}\rangle
\]
在 \(q\bar qg\) 非单态的 \(\epsilon^{-4},\ldots,\epsilon^0\) 单独贡献。三体相空间和 Born 归一化都用 \(d=4-2\epsilon\) 维，取 \(\mu=Q\)。保留 \(a^3\) 系数，取 \(0<z<1\)，无接触项。这里没有加入对四、五体切口的积分减除。其有限项单独依赖正则化及归一化选择，不能当作物理总和，也不能与已经加入积分天线的三体结果相加。

* [ibp_vv.json](../results/ibp_vv.json) 给出各色四阶至单阶极点，[ibp_raw.json](../results/ibp_raw.json) 给出各色有限项。角度依赖由边界确定的单积分和已有的三体多对数投影给出。没有把单积分统一化成多对数闭式。
* [ibp_raw_check.json](../results/ibp_raw_check.json) 核对直接维数正规化振幅与展开后算符。[ibp_insertions.json](../results/ibp_insertions.json) 给出积分减除算符的代数检查和原文约定差异。
* 本页的颜色顺序是 \(C_F^3,C_F^2 C_A,C_F C_A^2,C_F^2 f,C_F C_A f,C_F f^2\)，\(f=T_F n_f\)。JSON 中以星号表示乘法及幂。

## 1. 保留维数依赖的三体权重

令 \(Y=U=s_{qg}/Q^2,Z=V=s_{\bar qg}/Q^2,W=1-Y-Z\)，全出射、三个不变量均为正。令
\[
 F_\epsilon=(1-\epsilon)(Y/Z+Z/Y)+2W/(YZ)-2\epsilon,\quad
 r(\epsilon)=e^{\gamma_E\epsilon}/\Gamma(1-\epsilon),\quad
 M=r(\epsilon)(YZW)^{-\epsilon}.
\]
对任意按照下文约定归一的振幅核 \(G\)，角度投影是
\[
\mathcal L[G]=C_F\int_0^1\frac{t^2v^2}{2d_t}\,dt\,
 \left(G(a_t,b_t,c_t)+2G(c_t,b_t,a_t)\right),\quad
d_t=1-zt,\quad v=\frac{1-t}{d_t},\quad
a_t=\frac{(1-z)t}{d_t},\quad b_t=1-t,\quad c_t=ztv.
\]
首项是 \(q\bar q\)，后者是互为电荷共轭的 \(qg,\bar qg\)。树项为 \(\mathcal L[M F_\epsilon]\)。\(T_j=[\epsilon^j]M F_\epsilon\)，并令 \(m=-\ln(YZW)\)。为有限项需保留
\[
 [\epsilon^{0,1,2,3,4}]M=
 \left(1,m,\frac{m^2}2-\frac{\pi^2}{12},
 \frac{m^3}6-\frac{\pi^2m}{12}-\frac{\zeta_3}3,
 \frac{m^4}{24}-\frac{\pi^2m^2}{24}-\frac{m\zeta_3}3+\frac{\pi^4}{1440}\right).
\]

## 2. 一圈非单态核

[Garland 等 hep-ph/0112081v1](https://arxiv.org/pdf/hep-ph/0112081v1) 正文第 3 页（PDF 4）式 (2.8)–(2.10) 的树平方是 \(4(N^2-1)(1-\epsilon) F_\epsilon\)。用相同因子除该文第 10–11 页（PDF 11–12）式 (4.12)–(4.14) 的两倍实干涉，得到
\[
 V_\epsilon=\frac{C_A[f_1(Y,Z)+f_1(Z,Y)]+(C_A-2C_F)[f_2(Y,Z)+f_2(Z,Y)]}
 {2(1-\epsilon)}-\frac{b}{\epsilon}F_\epsilon,\qquad b=\frac{\beta_0}{2}.
\]
取 \(1/N=C_A-2C_F\)。此处 \(f_i\) 表示已用实部、\(\overline{\rm MS}\) 给定的泡与盒图替换后的原文有理组合。\(-b F_\epsilon/\epsilon\) 已含耦合反项。公式直接按原文 TeX 的 `3jme.tex` 第 1371–1409 行录入 [ibp_raw_check.py](../src/ibp_raw_check.py) 的 one_loop。另一份 [ibp_vv.py](../src/ibp_vv.py) 的 hard 按主积分及维数幂分组，独立实现同一输入。

记
\[
 D(\epsilon)=e^{\gamma_E\epsilon}\frac{\Gamma(1+\epsilon)\Gamma^2(1-\epsilon)}
 {\Gamma(1-2\epsilon)}\cos(\pi\epsilon)
 =1-\frac{7\pi^2}{12}\epsilon^2-\frac73\zeta_3\epsilon^3
 +\frac{73\pi^4}{1440}\epsilon^4+O(\epsilon^5).
\]
泡取 \(D(\epsilon)s^{-\epsilon}/[\epsilon(1-2\epsilon)]\)，满足该文第 46 页（PDF 47）式 (A.4)，已吸收公共的 \(i/(16\pi^2)\)、耦合和尺度。对正数 \(y,z',w\) 且三者和为 1，定义
\[
 L(x,h)=e^{-\epsilon h}\sum_{j\ge1}\epsilon^j \operatorname{Li}_j(-x).
\]
则相同约定下
\[
 (1-2\epsilon)\mathrm{Box}^6(y,z',1)=
 \frac{D(\epsilon)}{w\epsilon^2}
 \left[L(w/z',\ln y)+L(w/y,\ln z')-L(w/(yz'),0)\right].
\]
以原文 (A.3) 消去六维盒后，四维单质量盒中出现
\({}_2F_1(1,-\epsilon;1-\epsilon;-x)=1-\sum_{j\ge1}\epsilon^j\operatorname{Li}_j(-x)\)。
泡项抵消常数 1，括号中一次项由 \((1+w/y)(1+w/z')=1+w/(yz')\) 消失。取到 \(j=4\) 足够。多对数的负实参数沿负轴实延拓。

独立核验时，直接在六维盒 Feynman 参数中取 \(x_1=st,x_2=s(1-t),x_3=(1-s)u,x_4=(1-s)(1-u)\)。Jacobian 为 \(s(1-s)\)，多项式为 \(s(1-s)[A u+B(1-u)]\)，其中 \(A=yt,B=z'+(1-z')t\)。积分 \(s,u\) 得
\[
 (1-2\epsilon)\mathrm{Box}^6=-D(\epsilon)\int_0^1
 \frac{A^{-\epsilon}-B^{-\epsilon}}{\epsilon(B-A)}dt.
\]
该表示不经过四维盒和维数移位。它同时固定了符号与物理支。另将去极点后的一圈常数与 [hep-ph/0505111v3](https://arxiv.org/pdf/hep-ph/0505111v3) 第 32 页（PDF 33）式 (5.11)–(5.15) 核对，加入两体虚因子及相应的 \(7\pi^2/12\) 归一化转换。五个不变量点上 40 位工作精度的最大绝对差为 \(1.70\times10^{-36}\) 以内。

## 3. 一般双虚极点

沿用 [高阶极点页](ibp_poles.md) 的 \(S,\ell,c,J=\ell-c\)。令
\[
 q=-S/\epsilon^2+J/\epsilon,\quad
 K=(67/18-\pi^2/6)C_A-10 f/9,\quad
 L_2=\frac{3 S\beta_0}{8\epsilon^3}
 -\frac{K S+\beta_0 J}{4\epsilon^2}
 +\frac{K\ell/2+(2\gamma_1^q+\gamma_1^g)/8}{\epsilon}.
\]
\(q,L_2\) 是 \(\ln |Z_{\rm IR}|^2\) 的前两阶系数。\(\gamma_1^q,\gamma_1^g\) 取 [Becher 和 Neubert 0903.1126v5](https://arxiv.org/pdf/0903.1126v5) 第 39–40 页（PDF 40–41）式 (A3)–(A5)，该文的展开参数是 \(a/2\)，见 [ibp_insertions.py](../src/ibp_insertions.py) 的 gq、gg。对有限的
\[
 H=V_\epsilon-qF_\epsilon,\qquad h_j=[\epsilon^j] M H
\]
保留至 \(h_2\)。其中 \(H\) 的显式 \(f\) 项为零。令 \(P_j=[\epsilon^j](q^2/2+L_2)\)。双虚的各极点是
\[
 [\epsilon^i] C_{VV}=\mathcal L\left[
 \sum_{j=-4}^{i} P_j T_{i-j}-S h_{i+2}+J h_{i+1}\right],\quad
 i=-4,-3,-2,-1,\qquad h_{j<0}=0.
\]
以上程序按符号颜色多项式取系数。九个指定点的双指数积分在 40 位工作精度下将每步细分数从 12 加到 18，\(z\ge0.9\) 从 18 加到 24，所见最大绝对变动为 \(4.45\times10^{-18}\) 以内。与独立高两阶闭式的最大绝对差为 \(6.1\times10^{-28}\) 以内。对 \(C_F f^2\) 的低两阶直接比较树级耦合反项，最大绝对差为 \(1.59\times10^{-29}\) 以内。这些为观测差异，没有给出严格的求积误差界。

## 4. 未加积分减除的双虚有限项

原文有限余项与极点算符的分拆会保留部分有限项在算符中。取 hep-ph/0112081v1 第 9–10 页（PDF 10–11）式 (4.2)–(4.11)。令
\[
 I=2\operatorname{Re} I^{(1)}(\epsilon)=q+D_0+\epsilon D_1+O(\epsilon^2),\quad
 B_{qg}=B_{\bar qg}=3C_A/4+b/2,\quad B_{q\bar q}=3(2C_F-C_A)/2.
\]
对 \(s=Y,Z,W\)，\(E_s=C_A,C_A,2C_F-C_A\)，\(B_s\) 取对应偶极。于是
\[
 I=-r(\epsilon)\cos(\pi\epsilon)\sum_s s^{-\epsilon}
 \left(\frac{E_s}{\epsilon^2}+\frac{B_s}{\epsilon}\right),\quad
 D_0=\sum_s(-E_s\ln^2s/2+B_s\ln s)+7\pi^2 S/12,
\]
\[
 D_1=\sum_s(E_s\ln^3s/6-B_s\ln^2s/2)-7\pi^2J/12+\zeta_3 S/3.
\]
因为只有一个颜色张量，合并二圈干涉及一圈平方后，含一圈虚部的交叉项消去。要在已发表有限余项之外加入
\[
 M\left[I V_\epsilon+\left(X-\tfrac12I^2\right)F_\epsilon\right],\qquad
 X=-\frac b\epsilon I+
 e^{-\gamma_E\epsilon}\frac{\Gamma(1-2\epsilon)}{\Gamma(1-\epsilon)}
 \left(\frac b\epsilon+K\right)I(2\epsilon)
 +r(\epsilon)\frac{2H_q+H_g}{2\epsilon}.
\]
这里 \(H_q,H_g\) 是文献的 Catani 常数，区别于上节 \(H\)。直接展开得到 \([X]_{\rm poles}=L_2\)，
\[
 X_0=bD_1+K D_0+\frac{\pi^2}{4}\left(\frac{bJ}2-\frac{KS}4\right)-\frac{7\zeta_3 bS}{12}.
\]
故 [ibp_raw.py](../src/ibp_raw.py) 所算的算符有限项为
\[
 \mathcal L\left[\sum_{j=-4}^{-1}P_j T_{-j} - S h_2+J h_1+D_0 h_0+
 \left(X_0-\tfrac12 D_0^2\right)T_0\right].
\]
\(I\) 本身的二次项已相消。显式保留 \(h_2\) 很重要，仅用四维一圈有限项会漏掉 \(-S h_2\)。

原文第 12、35 页（PDF 13、36）式 (4.17)、(4.25) 的有限余项通过项目的 [amplitude_antenna.py](../src/amplitude_antenna.py) 和 [amplitude_qqg.py](../src/amplitude_qqg.py) 提取并投影。具体调用 EERAD3 源中的 \(A_{20},\ldots,F_{20}\) 和 \(A_{11},\ldots,F_{11}\) 两套，**不取**含积分减除补偿的 \(A_R,\ldots,F_R\)。设按该投影器的 \(1/8\) 因子分别把两套合并为 \(A',\ldots,F'\)，则本页六色依次为
\[
 (8C',-4B'-8C',2(A'+B'+C'),-8E',4(D'+E'),8F').
\]
这是由原文 \(N^2,1,N^{-2},Nn_f,n_f/N,n_f^2\) 和 \((N-1/N)=2C_F\) 换基所得。投影器使用钉住版本的 EERAD3 文件，遵循同一测量约定。此处复用其两套输入，未独立重算二圈四点振幅。

对 \(C_F f^2\) 可在相点级严格检验。原文第 30、45 页（PDF 31、46）式 (4.23)、(4.31) 合并后，该色有限余项为
\[
 2T_0\left[
 \frac{-17\pi^2-20(l_Y+l_Z)+3l_Y l_Z+15(l_Y^2+l_Z^2)/2}{108}
 +\frac{2\pi^2+l_Y l_Z+(l_Y^2+l_Z^2)/2}{36}\right],\qquad l_i=\ln i.
\]
加入算符有限项后逐项化为 \(4 T_2/9\)，等于单独的耦合反项。另在两个相点，直接用 \(\epsilon=\pm10^{-12}\)、76 位精度对未展开的一圈、Catani 算符与六维盒作数值计算，扣去上节的极点并取对称平均。重建的六色算符有限项与展开公式的最大绝对差为 \(5.94\times10^{-20}\) 以内。该检验不包含已发表的两圈余项。

## 5. 匹配后的积分减除与两处原文核对

用 [Del Duca 等 1606.03453v2](https://arxiv.org/pdf/1606.03453v2) 第 3、17–19 页（PDF 4、18–20）式 (2.10)、(4.16)–(4.29) 的积分减除结构。以 \(F\) 代表未展开的局部三体树核，在一维颜色空间
\[
 I_1=-q+r_0+\epsilon r_1+O(\epsilon^2),\quad V=qF+H,\qquad
 \Delta_{\rm sub}=(J_2+\tfrac12 I_1^2)F+I_1 V.
\]
此处先剥掉各阶的 \(a\)。使用原文 (4.27) 的形式时，令 \(I_1=r(\epsilon)\widehat I_1\)，两次取值都抽出相同的 \(r(\epsilon)\)。明确写成
\[
 J_2=\frac{r(\epsilon)^2}{2\epsilon}
 \left[\left(\beta_0+2\epsilon K-\epsilon^2\beta_0\pi^2/4\right)\widehat I_1(2\epsilon)
 -\beta_0\widehat I_1(\epsilon)-(2H_q+H_g)\right]+O(1).
\]
其中 \(H_q,H_g\) 用 hep-ph/0112081v1 (4.9)–(4.10) 的常数。\(\widehat I_1(2\epsilon)\) 有相同的常数级正则项，因此任意 \(r_0,r_1\) 都不进入 \(J_2\) 的极点。程序独立展开
\[
 [J_2]_{\rm poles}=
 -\frac{3S\beta_0}{8\epsilon^3}
 +\frac{KS+\beta_0J}{4\epsilon^2}
 +\frac{-KJ/2+\pi^2\beta_0 S/32-(2H_q+H_g)/2}{\epsilon}.
\]
代入二圈反常维数，逐色验得 \([J_2]_{\rm poles}=-L_2\)。结合 \(\Delta_{\rm sub}\) 的其他项，任意 \(H\) 常数、一次项和任意 \(r_0,r_1\) 下，四阶至单阶极点全消。这里使用三硬腿的积分算符结构，未将 RR 与 RV 在两个较低阶极点分别积分，也未证明完整减除程序在所有五体局部极限可积。

该匹配涉及原文两个需注意的差别。源码核对了 `ee3jets_paper_v2.tex` 的 (4.19) 与 (4.27)。

1. 若把第二个参数的变换理解成连 \(r(\epsilon)\) 也换为 \(r(2\epsilon)\)，用一致的 \(H_g\) 时会留下 \(-\pi^2\beta_0 S/(32\epsilon)\)。抽出同一因子等效于在含 \(r\) 的完整 \(I_1(2\epsilon)\) 上用比值 \(r(\epsilon)/r(2\epsilon)=1+\pi^2\epsilon^2/4+O(\epsilon^3)\)。此处明确选择前述匹配解释，未假定原始代码如何实现。
2. 该文 (4.19) 的 \(H_g\) 含 \(-205 C_A f/54-C_F f\)。hep-ph/0112081v1 (4.9) 用 \(1/N=C_A-2C_F\) 换基给 \(-116 C_A f/54+C_F f\)，其余项一致。只按原文 (4.19) 代入共同预因子公式仍留下 \(f(89C_A+108C_F)/(108\epsilon)\)。两种原样代入的非零差异均保存在结果中。此为对所列版本公式的比较，不能据此推断作者的数值代码存在相同问题。

为核对常数而不使用三体相消条件，再从有独立积分结果的两硬腿算例抽出 \(J_2\)。对两条硬腿 \(\ell=0\)，取对应的 \(S,c\)。以归一化到维数正规化 Born 的一圈有限余项 \(H^{(2\text{腿})}\) 为输入，算
\[
 [J_2^{(2\text{腿})}]_{\rm poles}
 =\left[\frac{RR+RV}{\mathrm{Born}}+q^2/2+q H^{(2\text{腿})}\right]_{\rm poles}.
\]
这里实项取全部相空间积分。用 [hep-ph/0403057v2](https://arxiv.org/pdf/hep-ph/0403057v2) 第 9、12、15 页（PDF 10、13、16）(4.6)、(4.29)、(4.34)、(4.49)–(4.53) 的 \(q\bar q\) 和 [hep-ph/0502110v1](https://arxiv.org/pdf/hep-ph/0502110v1) 第 2、5–7 页（PDF 3、6–8）(3.3)、(5.1)–(5.2)、(5.9)–(5.11) 的 \(gg\)，两者均与用反常维数所得的负 \(L_2\) 恒等。这里有一处可独立定位的输入差异。hep-ph/0403057v2 (4.34) 的 \(n_f/\epsilon\) 系数写成 \(19/2-7\pi^2/36\)，而 hep-ph/0505111v3 第 33 页（PDF 34）式 (5.20) 为 \(19/12-7\pi^2/36\)。裸三体一圈无该味数项，所以它正是 (4.29) 有限项 \((19/4-7\pi^2/12)\) 乘 UV 系数 \(1/3\)。程序使用这一独立理由及后一篇公式，并保留前者原样代入的差值。调试时曾把纯文本转换的 (5.10) 分母和 (5.11) 有限项误识为另一分母与单极点，已回查 `h.tex`，实际为 \(-523/12\) 与有限的 \(n_f/N\) 项。

## 6. 复算

按顺序执行下列命令。最后一个角投影依赖项目的 `amplitude_qqg.py`、`amplitude_antenna.py` 及相同版本的 EERAD3 数据。所有运算均从项目根目录启动。

```bash
python src/ibp_insertions.py
python src/ibp_vv.py
python src/ibp_raw_check.py
python src/ibp_raw.py
python tests/test_ibp_vv.py -v
```

九点算符有限项采用 36 位精度，双指数网格从每单位 12 增至 16 个步长，\(z\ge0.9\) 则为 18 增至 22，最大绝对变动 \(2.48\times10^{-17}\) 以内。两套余项的角投影采用 NumPy longdouble，级数阶数从 64 增至 86，六色最大绝对变动约 \(1.36\times10^{-14}\)。\(C_F f^2\) 单独与树级反项比较，九点最大绝对差 \(2.60\times10^{-15}\) 以内。输出中保留工作位数，不表示余项及总和有 36 位可靠精度。若平台的 longdouble 与 double 同精度，舍入误差可能增大。三项新增测试覆盖两套包容天线的所有极点、共同预因子选择的两种残差、六维盒至二次项、一圈换腿和 \(f^2\) 解析及数值恒等式。
