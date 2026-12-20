# 初级线局域匹配的全角解析式

取 Born 归一化、\(a=\alpha_s/(2\pi)\)、\(d/dz\)、\(\mu=Q\)，以下均为 \(a^3C_F^2T_Fn_f\) 的去色系数。结果限于 \(0<z<1\) 及两端消失的光滑角权。依 [零虚度匹配](primary_match.md) 的切割恒等式，

\[
 [C_F^2T_Fn_f]C=V-2X+P_{SS}+P_{\rm fin}+
 \underbrace{D_3-\tfrac{10}{9}F_0}_{\mathcal D}+
 \tfrac23\int_0^1\frac{du}{u}\,[F(u)-F_0].
\]

这次完整算出了括号下的 \(\mathcal D\)，包括 \(D_3,F_0\) 各自的解析式、双端展开和九个矩。最后一个实辐射积分及其余切割不在此结果内。不可再把原始 VV、整套积分天线或 \(F_0\) 的另一份估计与 \(\mathcal D\) 相加。零角和背端的 \(\delta\) 项也未分给这一局域块。

## 1. 可直接使用的有限和

令 \(x=\sqrt{z/(1-z)}>0,\ q=i x,\ r=\sqrt z>0\)。记 \(G(a,w;t)\) 的核为 \(dt/(t-a)\)，内端点为 0。积分路径是到 \(q\) 的正虚半直线或到 \(r\) 的正实线段。纯零词分别取 \((\log x)^n/n!\) 和 \((\log r)^n/n!\)，即虚轴上的 \(G(0;q)=\log(q/i)\)。其余递推按 shuffle 正则化，空词取 1。全表只用字母 \(0,1,-1\)。

文件 data/loc3_combined.json 中两个键 D3、F0 给出本节最终公式。D3 为 60 项、权至 4，仅用 \(q\)。F0 为 58 项、权至 3，其中 \(q\) 项 17 条，另 41 条用 \(r\)。每行 \([t,w,i_2,i_3,m,l,[p_0,\ldots,p_N]]\) 表示

\[
 T=\begin{cases}q&t=\text{q}\\r&t=\text{y}\end{cases},\qquad
 \pi^{2i_2}\zeta(3)^{i_3} G(w;T)\,
 \frac{T^m\sum_{j=0}^{N}p_jT^j}{l\,(1-z)^{[t=\text{y}]}}.
\]

同一键下逐行相加。表内全部数字是整数，未引入拟合。取 \(q\to-q\) 并对词中字母同时反号实现复共轭，配对后和为实数。第二张表 data/loc3_exact.json 提供分解好的 \(A,A_{S,1},A_{S,2},H_0,\Delta,E_{20},E_{11}\)，分别用 A、logS、logS2、H0、extra、E20、E11 记。每行 \([w,i_2,i_3,[a,b,c],l,p]\) 的因子为

\[
 \pi^{2i_2}\zeta(3)^{i_3}G(w;q)
 \frac{\sum_jp_jq^j}{l q^a(q-1)^b(q+1)^c}.
\]

精确约分后所有行均有 \(b=c=0,\ a\in\{8,10\}\)。这也是小角直接求和要增加工作精度的原因。

## 2. 积分输入和重数

沿用 [三体虚图](ibp_vv.md) 的 CDR 和 Catani 约定。令 \(y=s_{1g}/Q^2,\ w=s_{2g}/Q^2,\ S=1-y-w,\ T=y/w+w/y+2S/(yw)\)。树和一圈干涉来自 src/ibp_vv.py 中按 hep-ph/0505111 式 (5.11) 到 (5.15) 写出的 antenna_h0，含二腿虚因子。一圈 \(H\) 为函数的第一返回值减 \((-8+7\pi^2/6+3\ln S-\ln^2S)T\)。为便于复核，令
\[
 R(S,a)=\ln S\ln a+\operatorname{Li}_2(1-S)+\operatorname{Li}_2(1-a)-\zeta_2 .
\]
则
\[
\begin{aligned}
 H={}&-[2R(S,y)+2R(S,w)+3\ln S]T+
 \frac{4S}{1-S}+4\ln S\left(\frac{2S}{1-S}+\frac{S^2}{(1-S)^2}\right)\\
 &+\sum_{(a,b)=(y,w),(w,y)}\left[
 -\frac{S+b}{a}+\frac{S}{S+a}
 +\ln a\left(\frac{Sa}{(S+b)^2}+\frac{4S+a}{S+b}\right)
 +\frac{2(2S+a)}bR(S,a)\right].
\end{aligned}
\]

\(E_{20}\) 和 \(E_{11}\) 是两圈乘树、一圈平方的 Catani 有限余项在本颜色投影下的贡献。输入通过 src/amplitude_antenna.py 校验 EERAD3 的 vvirtZQ.f 后读取 tjme20、tjme11，未加入 tjmeRR。旧 src/primary_match.py 的 proof() 在积分前完成极点合并，故这里只对有限结果作四维测量。维数相空间、耦合反项和高阶 \(\epsilon\) 项的合并见 [零虚度匹配](primary_match.md)。本次未重新生成两圈振幅。

令 \(D=1-zt\)，固定 \(z\) 后取
\[
 U=\frac{zt(1-t)}D,\quad W=\frac{(1-z)t}D,\quad B=1-t,\qquad
 J=\frac{t^2(1-t)^2}{2D^3}.
\]
三体测量对 \(f(y,w,S)\) 的投影为
\[
 \mathcal L[f]=\frac12\sum_{\sigma\in S_3}\int_0^1 J\,f\!\left(\sigma(U,W,B)\right)dt .
\]
这来自三种无序测量对，\(t\leftrightarrow(1-t)/(1-zt)\) 交换 \(W,B\) 并保持 \(J|dt|\)。对 \(y,w\) 对称的项，等价于旧 project 中 \((y,w,S)=(W,B,U)\) 一次和 \((U,B,W)\) 两次。新程序的公共有理因子为 \(-J/4\)，故这些项乘 \(-2\)。旧 E20、E11 表已吸收一次反号，投影只积至 \(1/(1+\sqrt{1-z})\) 并求六置换。把它扩大到全域再乘颜色系数 \(-8\)，对旧 terms_for 的乘数恰为 \(-4\)。

由此得到
\[
 A=\mathcal L[T],\quad A_{S,j}=\mathcal L[T\ln^j S],\quad H_0=\mathcal L[H],
\]
\[
 \Delta=\mathcal L\!\left[T\left(\frac{\pi^2\ln S}6+
 \frac{146\ln S}{27}+\frac83\ln(yw)-\frac{7\pi^2}{18}
 +\frac{37}9\zeta_3-\frac{5867}{324}\right)-\frac{H\ln(yw)}3\right],
\]
\[
 D_3=E_{20}+E_{11}+\Delta,\qquad
 F_0=2(B_{FF}+2B_X-H_0)-3A .
\]
\(B_{FF},B_X\) 来自 arXiv:1801.03219 的 NLO 附件及 src/nlo.py 的归一化，\(B_X\) 为 identical 函数。把初级标记胶子和次级母粒子都视为无质量、分别作同一减除，产生系数 2。soft_mass_poly 以 \(\ln u\) 升幂给出
\[
 (A_{S,2}-3A_{S,1}+(5-\pi^2/3)A+F_0,\ 3A-2A_{S,1},\ A).
\]

## 3. 双重迭代积分如何化为一个变量

src/loc3_generate.py 的输入词用 \(G(h;w)G(g;y)\)，第二个词的内部编码 \(0,1,2,3\) 依次指 \(0,1,1-w,-w\)。例如
\[
 \ln S=G(1;w)+G(1-w;y),\qquad
 \operatorname{Li}_2(y+w)=-G(-w,1-w;y)-G(1;w)G(-w;y)-G(0,1;w).
\]
第二式对 \(y\) 求导并取 \(y=0\) 即可核实。再用 \(\operatorname{Li}_2(1-a)=\zeta_2-G(1,0;a)\)，所有乘积均由 shuffle 化为输入词。将 \(y,w,S,1-y,1-w,1-S\) 及其微分代入测量映射，得到 \(t\) 平面的五个点
\[
 \lambda=(0,1,1-q^{-2},1-q^{-1},1+q^{-1}).
\]
源项逐项作精确部分分式。对 \((t-\lambda_a)^n f(t)\)，\(n\ne-1\) 时取
\(P=[(t-\lambda_a)^{n+1}-(-\lambda_a)^{n+1}]/(n+1)\)。
分部积分给 \(P(1)f(1)-\int_0^1P f'\,dt\)，后者的词权减一。若 \(n=-1\)，直接前缀一个 \(\lambda_a\)。输入的两个端点都没有有理高阶极点，递推产生的端点极点至多一阶。按同一个截断取对数常数项，分部积分的加减都有效。

对含可动字母的 \(G(a_1,\ldots,a_n;t)\)，令 \(a_0=t,\ a_{n+1}=0\)。删去第 \(j\) 个字母的子词乘
\[
 d\log(a_{j-1}-a_j)-d\log(a_{j+1}-a_j)
\]
得到其全微分的第 \(j\) 项。恒等重字母的零差项两侧成对消去。输入使用旧 deltas 的导数规则，沿 \(t\) 路径逐次降权，边界取 \(t\to0^+\) 的 \(\ln^0 t\) 项。在 \(G(\lambda_{i_1},\ldots,\lambda_{i_k};1)\) 上再次用同一规则沿 \(q\) 求导。所有非零差均为有理常数乘 \(q^a(q-1)^b(q+1)^c\)，故最终只需三个字母。\(q\to0\) 时若含任何移动极点，该极点逃至无穷，正则常数为零。其余是普通 \(0,1\) 词在 1 的正则值，最高权四，利用 shuffle 和多重 zeta 恒等式给出。

第一层边界不能一律把每个小变量取零。记 \(\eta=z\) 或 \(1-z\)。两个小变量同阶时，若 \(y\sim\eta t,\ w\sim(1-\eta)t\)，只需 \(0,-w\) 两字母。换元 \(v=y'/(y'+w)\) 将终点化为 \(\eta\)，末尾零词必须保留基点伸缩 \(\ln(1-\eta)\)。若 \(w\to1\)，则 \(1-w=t\)，缩放 \(y'=tv\) 即可。若 \(y\to1\)，\(w\sim\eta t\)，把路径切为 \((0,\delta),(\delta,1-\delta),(1-\delta,y)\)，其中 \(t\ll\delta\ll1\)。在首段用 \(v=y'/(y'+w)\)，尾段用 \(v=w/(1-y')\)，中间段令 \(w=0\)。前后两段均显式保留 \(\ln\eta\)。按路径乘法对词的全部双切分求和再取常数项，中间截断对数消失。程序 lower、upper_g、initial 分别实现这些变换。由 \(\ln z=2G(0;q)-G(1;q)-G(-1;q)\) 及 \(1-z=1/(1-q^2)\)，这些边界也只含相同字母。

NLO 中含 \(\sqrt z\) 的项用实轴 \(r\)，含 \(b=(1+q)/2\) 的项用虚轴 \(q\)。src/loc3_mom.py 的 basis 函数按逐次求导将附件的多对数改写为词。例如 \(\operatorname{Li}_3(b)=\operatorname{Li}_3(1/2)+\operatorname{Li}_2(1/2)G(-1;q)+\ln2\,G(-1,-1;q)-G(-1,-1,1;q)\)。取实部通过字母反号平均。g25 的表存 \(i\,g_{25}\)，配合角前因子 \(1/(r^9\sqrt{1-z})=-i(q^2-1)^5/q^9\) 后是实系数。最终表由 src/loc3_combined.py 作精确合并。

## 4. 双端和反演常数

设 \(d=z\) 或 \(1-z,\ L=\ln d\)。小角令 \(v=x\)，背端令 \(v=1/x\)，两侧都有 \(v=\sqrt{d/(1-d)}\)。小角的 \(G(w;q)\) 直接在 \(v=0\) 递推含对数幂级数，背端需要反演矩阵。定义 \(U(w)=\operatorname{Reg}G(w;1)\) 为实轴正则值，\(\mathcal P(0)=-e_0,\ \mathcal P(a)=e_a-e_0\) 对 \(a=\pm1\) 给出 \(q=1/t\) 下的核变换。记 \(U_{\rm rev}(w)=(-1)^{|w|}U(\operatorname{reverse}(\mathcal Pw))\)，并线性作用于各个词。用相邻切词卷积为乘法，得到

\[
 C=\exp\left[\tfrac{i\pi}2(e_0+e_1+e_{-1})\right] U_{\rm rev}
 \exp[-i\pi e_1]\,U\,\exp[-\tfrac{i\pi}2 e_0].
\]
这是把虚轴路径拉到正实轴上方。从右到左依次为起点切向旋转、到 1 的实路径、从上方顺时针绕 1 的小半圆、到无穷的实路径和终点切向旋转。这里 \(e_0\) 表示数字 0 对应的对数核。若 \(G_-\) 从负虚轴出发并取 \(G_-(0;-iv)=\ln v\)，则
\[
 G(w;i/v)=\sum_{w=ab}G_-(\mathcal P a;-iv)\, C(b).
\]
\(U\) 按 src/moments_euler.py 的交错多重 zeta 系统精确解出，至权五时每个权重可容许的词数依次为 \(1,4,12,36,108\)，二至五权约化后的秩为 \(4,12,36,108\)。没有用数值拟合边界。

把上述两侧的级数分别乘 Laurent 前因子后，任一行单独可能到 \(v^{-10}\)，但每个物理组合中所有低于 \(v^{-2}\) 的项精确消去。再用
\[
 v^n\ln^jv=d^{n/2}(1-d)^{-n/2}\left(\frac{L-\ln(1-d)}2\right)^j
\]
得到 results/loc3_end.json。第一层键 0 和 1 指小角与背端，第三层整数键是 \(d\) 幂次的两倍。已算至 \(d^3\)，此范围内所有半整数幂均消失。F0 和 \(\mathcal D\) 的 NLO 部分使用旧附件的精确端点表。另用 tests/loc3_series.py 从合并表独立复核端点，不读取 NLO 附件的展开。对实轴词取 \(h=1-\sqrt z\)，字母变为 \(1-a\in\{0,1,2\}\)，以 \(U(w)\) 为正则边界递推 \(h^n\ln^j h\)，再用 \(d\ln h/d\ln(1-z)=(1+1/\sqrt z)/2\) 和 \(\ln h=L-\ln2+o(1)\) 展开。对两侧、两项 \(D_3,F_0\) 的 \(d^{n/2}\) 系数从 \(n=-10\) 到 6 逐一相减，68 个差多项式全为精确零，见 results/loc3_series_check.json。

局域项的领先幂为
\[
\begin{aligned}
 z\,\mathcal D(z)&=\frac5{24}L^2-\frac{33}8 L-\frac{119}{1728}
 -\frac{5\pi^2}{36}+3\zeta_3+o(1),\qquad d=z,\\
 (1-z)\mathcal D(z)&=-\frac{20}9 L^3+\left(-\frac{65}6+\frac{2\pi^2}9\right)L^2
 +\left(-\frac{421}{18}-12\zeta_3+\frac{34\pi^2}{27}\right)L\\
 &\quad-\frac{98}3\zeta_3-\frac{877}{108}-\frac{28\pi^2}{81}
 +\frac{8\pi^4}{45}+o(1),\qquad d=1-z .
\end{aligned}
\]
这些系数属于局域项。用整色因子化结果检验时，还要加入式首其余切割。

## 5. 角矩和独立验证

对 \(M_k[f]=\int_0^1 6z^{k+1}(1-z)f(z)\,dz\)，有
\[
 6z^{k+1}(1-z)dz=\frac{12q^{2k+3}}{(q^2-1)^{k+4}}\,dq .
\]
相乘后逐项作有理分式。简单极点直接给 \(C(a,w)\)，其余对 \((q-a)^n\) 作分部积分直至词耗尽。低端的常数必须在同一 \(z\) 截断下取出。若原函数含 \(q^mG(w;q)\) 且 \(m<0\)，即使用了单位切向，也要从 \(n+m<0\) 的级数项中按上节换元取出 \(d^0L^0\) 的贡献。若直接删去全部发散幂而分别在 \(r,q\) 变量中取常数，再把通道相加，有限项可能不对。NLO 的实轴词用 \(z=r^2\) 积分，其上端只需 \(U\)。九个矩的精确系数见 results/loc3_mom.json。举例，

\[
\begin{aligned}
 M_0[A]&=4\pi^2-33,\\
 M_0[F_0]&=\frac{39013}{240}-\frac{925\pi^2}{36}
 -\frac{2863}{5}\zeta_3+\frac{109\pi^4}{10}
 -960\operatorname{Li}_4(1/2)+40\pi^2\ln^22-40\ln^42,\\
 M_0[D_3]&=\frac{2234}3-\frac{583\pi^2}{18}-\frac{5893}6\zeta_3+
 \frac{2069\pi^4}{720}+\frac{98}3\pi^2\zeta_3+640\zeta_5\\
 &\quad-\frac{2696}3\operatorname{Li}_4(1/2)-384\operatorname{Li}_5(1/2)
 -\frac{8\pi^4}{15}\ln2-\frac{16\pi^2}3\ln^32+
 \frac{337}9\pi^2\ln^22-\frac{337}9\ln^42+\frac{16}5\ln^52 .
\end{aligned}
\]
数值 \(M_0[D_3]=31.10104273392335065\)，\(M_0[F_0]=-33.91658170724300708\)，\(M_0[\mathcal D]=68.78613351974891407\)。对于旧表所用的 \(9B_{8,k}\) 窗口，只需对九个矩作有限二项式组合。旧的受控均值含 \(6(\widehat F_0-F_0)\)，故若只替换这两项，均值的变化量为 \(\delta D_3-(10/9+6)\delta F_0\)，协方差不变。results/loc3_moment_checks.json 按旧表记录这一单项改动，原三个幂矩最大改变量为 \(4.38\times10^{-5}\) 以内，九窗口为 \(3.98\times10^{-3}\) 以内。这个比较不涉及其他通道的任何更新。

| 验证 | 范围 | 观测到的最大差 |
|---|---|---:|
| 旧三体积分与新有限和，含旧 Catani 精度 | \(z=0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.95,0.99\) | \(2.28\,10^{-14}\) |
| 直接 tanh-sinh 积 \(A,A_{S,j},H_0,\Delta\) | \(z=0.03,0.37,0.92\) | \(3.71\,10^{-33}\) |
| 旧半域微分方程传输与新整域公式 \(E_{20},E_{11}\) | 同上 | \(1.44\,10^{-43}\) |
| 直接对附件函数逐个求九个矩 | Blc、Bnlc、Bqq | \(5.49\,10^{-32}\) |
| 旧 Dalitz 域积分与新角矩 \(M_0[E_{20}],M_0[E_{11}]\) | 两个 Catani 项 | \(1.84\,10^{-34}\) |
| 直接传输与符号反演矩阵 | \(x=1.2\)，120 个非空词 | \(1.58\,10^{-40}\) |
| 合并表与分解表，前者直接用 GPL 计算 NLO | 九个标准角 | \(2.41\,10^{-50}\) |
| 38、53 位求值及精确级数至 \(d^3\) | 两端 \(d=10^{-10}\) | 缩放偏差 \(5.00\,10^{-40}\) 以内 |

缩放偏差为绝对差除以 \(\max(1,|f|)\)。表中均为观测值，没有当成严格误差上界。两种求值器和反演矩阵比较属于一致性测试。旧振幅积分与新投影的核相同，积分和边界处理独立。原质量切割及四体减除的独立抽样见 [初级局域实图](primary_local.md)。

## 6. 重现

在项目根目录设置 PYTHONPATH=build/lib:src 和 OPENBLAS_NUM_THREADS=1。先依次运行 python src/loc3_generate.py、python src/loc3_combined.py、python src/loc3_end.py、python src/loc3_mom.py，再运行 python tests/loc3_check.py、python tests/loc3_series.py 和 python tests/loc3_mp.py。最后一个测试直接重做慢速高精度投影。只需求值时不必重新生成表。

~~~python
from mpmath import mp
from loc3 import evaluate, combined, endpoint, moment, bernstein
mp.dps = 40
print(evaluate('0.5')['local_match'])
print(combined('0.5'))
print(endpoint('D3', 1))
print(moment('F0', 0))
print(bernstein('local_match', 4))
~~~

evaluate 使用分解表和旧 NLO 函数。combined 使用合并表和实、虚两条路径的 Taylor 递推。两者都在 \(x>1\) 时使用反演，把数值连接常数在 \(x=1\) 连续匹配，符号端点和角矩则使用第 4 节精确矩阵。
