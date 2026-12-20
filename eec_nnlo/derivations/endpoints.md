# 两端 leading power 的解析计算

沿用 conventions.md，以 \(a=\alpha_s/(2\pi)\) 在 \(\mu=Q\) 展开，分母为 Born 截面。记 \(F=T_F n_f\) 和
\[
 S=\frac{(\sum_f e_f)^2}{\sum_f e_f^2}\frac{d^{abc}d^{abc}}{N_c},
 \qquad \frac{d^{abc}d^{abc}}{N_c}=\frac{(N_c^2-1)(N_c^2-4)}{N_c^2}.
\]
取 \(T_F=1/2\)。对 \(y=1-z\) 及 \(x=z,y\)，令 \({\cal L}_k(x)=[\ln^k(x)/x]_+\)。加号均作用在整个 [0,1]，用 \(f(x)-f(0)\) 替换测试函数。对背端即使用 \(f(z)-f(1)\)。令
\[
 {\cal E}_n=V_{0,n}\delta(z)+V_{1,n}\delta(y)
 +\sum_{k=0}^{n-1}c_{n,k}{\cal L}_k(z)
 +\sum_{k=0}^{2n-1}d_{n,k}{\cal L}_k(y)+R_n(z).
\]
这里 \(R_n\) 局部可积，允许端点的对数。Born 的两个 \(V\) 均为 \(1/2\)。本节确定到 \(n=3\) 的全部 \(c,d,V_1\) 和 \(n\le2\) 的 \(V_0\)。以下因子化输入来自文献。逐阶多项式演化、Fourier–Bessel 变换和归一化用本项目程序重新完成。结果没有使用任何本项目的三阶有限角度数据作拟合，因而可以检验独立算出的三阶子通道。单靠这些结果无法确定 \(R_3\)。

## 小角

采用 [Dixon, Moult, Zhu，1905.01310v1](https://arxiv.org/abs/1905.01310v1)，下称 DMZ。第 2–3 页式 (5),(6),(8)–(13) 给出累积量的因子化及 timelike DGLAP 演化。令 \(h=\alpha_s/(4\pi)=a/2\)、\(L=\ln(z Q^2/\mu^2)\)，jet 为行向量 \(J=(J_q,J_g)=\sum h^m J_m(L)\)，\(J_0=(1,1)\)。硬系数是列向量，记
\[
 H_\ell^{[k]}=\int_0^1 dx\,x^2\ln^k(x) H_\ell(x),\qquad
 H_0^{[k]}=\delta_{k0}(1/2,0)^T.
\]
\(P_T=\sum_{p\ge0}h^{p+1}P_T^{(p)}\) 的约定为
\[
 \gamma_p^{[k]}=-\int_0^1dy\,y^2\ln^k(y)P_T^{(p)}(y).
\]
先用 \(x^2\) 矩写累积量，再用 jet 的 RG 方程，
\[
 \Sigma_{\rm LP}=\int_0^1dx\,x^2 J(L+2\ln x)H(x),\qquad
 (-\partial_L+\beta(h)\partial_h)J
 =\int_0^1dy\,y^2 J(L+2\ln y)P_T(y),
\]
\(\beta(h)=-\sum_p\beta_p h^{p+2}\)。把移位 Taylor 展开得到严格的多项式递推
\[
 J_n'(L)=\sum_{m+p=n-1}\left[
 \sum_{k=0}^{m}\frac{2^k}{k!}J_m^{(k)}(L)\gamma_p^{[k]}
 -m\beta_p J_m(L)\right].
\]
其中上标圆括号是 \(L\) 导数。每阶至多 \(L^n\)，以 \(J_m(0)\) 固定积分常数。升到三阶的 \(J_3'\) 只需投到 quark 列。恢复 \(\mu=Q\) 后
\[
 \sum_k c_{n,k}L^k=2^{-n}\sum_{m=1}^n
 \sum_{k=0}^{m-1}\frac{2^k}{k!}J_m^{(k+1)}(L) H_{n-m}^{[k]}.
\]
将外层求和下限改成 0、内层上限改为 \(m\)，以 \(J_m^{(k)}(0)\) 代替导数因子，即为 \(V_{0,n}\)。因此 \(c_{3,0}\) 确实用到两圈 jet 常数，但无须 \(J_3(0)\)。正向三阶接触项另需 \(H^{[0]}_3,J_3(0)\) 的组合，或需要全角度积分与总截面。

DMZ 第 4–5 页式 (18),(20),(25),(26) 给出 jet 常数，尤其两圈常数的提取用到了求和规则。第 12–14 页 (A4)–(A14) 为矩输入。脚本从其附件 anc/EECsmallz 只提取 gT、dgT、ddgT、hee、dhee、J 和 beta 的所需数据。注意 [Ebert, Mistlberger, Vita，2012.07859v2](https://arxiv.org/abs/2012.07859v2)（EMV）第 18 页式 (3.12) 勘误涉及三圈 \(\gamma_{qg}\)。在本电流的三阶微分量中，三圈矩只以 \(J_0\gamma_2^{[0]} H_0^{[0]}\) 出现，程序仅导入 qq、gq，从未使用有误的三圈 qg。该简化不适用于 gluon Born 态。

## 背对背

输入取自 [Aglietti, Ferrera，2403.04077v2](https://arxiv.org/abs/2403.04077v2)（AF）第 6–8 页式 (14)–(21)、第 13–16 页式 (41)–(54)。沿用该文的重求和系数 \(A_j,B_j,H_j\)，此处 \(H_j\) 为其标量 hard function。它们在 \(u=\alpha_s/\pi=2a\) 中展开，原分母是总截面。令
\[
 L_b=\ln(Q^2 b^2/b_0^2),\quad b_0=2e^{-\gamma_E},\quad
 t=\ln(Q^2/q^2),\quad \bar\beta_i=\beta_i/4^{i+1}.
\]
对 \(u(q^2)=u+\bar\beta_0tu^2+(\bar\beta_0^2t^2+\bar\beta_1t)u^3+O(u^4)\) 定义
\[
 \sum_{j\ge1}u^jG_j=-\int_0^{L_b}dt\,[t A(u(q^2))+B(u(q^2))],
 \qquad T_0=1,\qquad nT_n=\sum_{j=1}^n jG_jT_{n-j}.
\]
\(T_n\) 是指数展开。还原 \(r_i=[a^i]\sigma_{\rm tot}/\sigma_0\) 后，被 Fourier–Bessel 变换的多项式为
\[
 W_n(L_b)=\frac12\sum_{i+j+k=n}r_i\,2^{j+k}H_jT_k
          =\sum_{j=0}^{2n}W_{n,j} L_b^j .
\]
此处用纯 \(L_b\) 对提取奇异项进行固定阶展开。指数大 \(b\) 的非微扰处方不进入系数。将 \(e^{\eta L_b}\) 代入核，先在 \( -1<\operatorname{Re}\eta<-1/4\) 的条件收敛域求普通 Mellin 积分，然后延拓至零附近的分布，
\[
 \frac{Q^2}{2}\int_0^\infty b\,db\,J_0(bQ\sqrt y)e^{\eta L_b}
 = -\eta y^{-1-\eta} M(\eta)
 = M(\eta)\left[\delta(y)-\eta\sum_{k\ge0}\frac{(-\eta)^k}{k!}{\cal L}_k(y)\right],
 \quad M(\eta)=e^{2\gamma_E\eta}\frac{\Gamma(1+\eta)}{\Gamma(1-\eta)}.
\]
这与 EMV 第 33–34 页式 (B.1)–(B.4) 的分布变换等价。令
\(M_j=M^{(j)}(0)=(1,0,0,-4\zeta_3,0,-48\zeta_5,160\zeta_3^2)_j\)，系数为
\[
 d_{n,k}=(-1)^{k+1}\sum_{j=k+1}^{2n}W_{n,j}\,j{j-1\choose k}M_{j-1-k},
 \qquad V_{1,n}=\sum_{j=0}^{2n}W_{n,j}M_j .
\]
AF 三阶匹配中使用了 EMV 的数据。对照 EMV 的符号结果能检验变换、符号和归一化，不能将两者当成两次独立三圈振幅计算。

## 结果、分布矩和尺度

完整一般颜色系数在 results/endpoints.json 的 exact 和 by_color 中。small 与 back 均按对数升幂排列。例取 \(C_F F^2\) 的三阶投影，
\[
\begin{aligned}
 c &= \left(\frac{88031}{9000}+\frac{\pi^2}{10},-\frac{8867}{2700},\frac{23}{90}\right),\\
 d &= \left(-\frac{49}{27}+\frac{28\pi^2}{27}+\frac89\zeta_3,
       \frac{62}{81}-\frac{4\pi^2}{9},\frac{22}{27},-\frac49,0,0\right),\\
 V_{1,3}&=-\frac{524}{81}+\frac{154\pi^2}{243}-\frac{4\pi^4}{405}-\frac{232}{27}\zeta_3.
\end{aligned}
\]
三阶两套加号系数均无 \(S\) 项。三阶 \(V_1\)、总截面和有限项的矩中有 \(S\)。取 \(N_c=3,n_f=5\)、\((\sum e)^2/\sum e^2=1/11\)，即 \(S=40/99\)，数值为

| \(k\) | \(c_{3,k}\) | \(d_{3,k}\) |
|---|---:|---:|
|0|358.920022770050|−464.628958930274|
|1|−129.716423765068|−856.210583883850|
|2|5.643611111111|−289.708480583107|
|3| |−93.628119943538|
|4| |−20.246913580247|
|5| |−1.185185185185|

EMV 第 12–13 页 (2.27)–(2.29)、第 16–18 页 (3.6)–(3.12)、第 34–35 页 (C.1),(C.2),(C.4) 给出两端、分布矩和总截面的约定。由全分布一阶加权矩 \(r_n/2\)，及 \(\int_0^1 \ln^k x\,dx=(-1)^k k!\)，有
\[
 M_2(n)\equiv \int_0^1 z R_n(z)\,dz
 =r_n/2-V_{1,n}-\sum_{k\ge0}(-1)^k k!(c_{n,k}-d_{n,k}),
\]
缺位的对数系数为零。因此此处 \(M_2\) 由守恒关系求得。不能再以同一关系作独立检验。三阶上述数值点的 \(M_2=203.8889826923194\)，\(V_{1,3}=-724.8014778336725\)。

对一般 \(L_R=\ln(\mu^2/Q^2)\)，先按需除以 \(1+\sum_{i=1}^3r_i a^i\)，再以
\[
 a(Q)=a(\mu)+\tfrac12\beta_0 L_R a(\mu)^2+
 \tfrac14(\beta_0^2 L_R^2+\beta_1 L_R)a(\mu)^3 +O(a^4)
\]
回代 **整个分布**，保留零阶接触项。对三阶正向接触项，本模块统一返回空值或抛出未完成异常，未使用零占位。

## 复算与验证范围

在项目根目录可离线运行

~~~sh
python src/endpoints.py
python tests/test_endpoints.py -v
~~~

输入 data/endpoints_dmz.json 和对照表 data/endpoints_emv.json 已随项目提供。可选联网重取运行 python src/endpoints_import.py，或将含 1905.01310.src、2012.07859.src 的目录作为唯一参数。来源是 arXiv 对应版本的 source archive。脚本核验 data/endpoints_sha256.json 中四个附件的 SHA-256，再解析算术表达式。EMV 附件取 anc/EEC_zTo0.m、anc/EEC_zTo1.m 的 quark 部分及 anc/BulkMomentz.m。其 \(\alpha_s\) 置为 \(2\pi a\)，\(n_f\to2F\)，\(T_F\to1/2\)，NFV 乘三阶对称张量及表示维数因子换为 \(S\)。对照表的 hg、hq、jq 是该文三阶常数的符号占位，从对照检查中排除该项。

测试独立对 LO timelike 核做 Mellin 积分及导数，检查 \(N=2\) 动量和 \(N=3\) 矩。另以数值微分验证 Gamma 核在 0 的六阶以内导数。两个端点的 18 个对数系数、3 个正向接触项、4 个背端接触项与 4 个 \(M_2\) 均和 EMV 附件精确相等，报告记录 29 个符号差。DMZ 第 6–7 页式 (28),(29) 的五味点解析式也作了复核。AF 第 21 页式 (70) 总截面归一化的输入与转换结果在印刷精度内一致。尺度检验直接对一般色因子多项式求导。单侧 lp 求值器在距离 \(10^{-51}\) 处的 30 和 70 位工作精度相对差小于 \(10^{-28}\)，仅检验领先幂计算的数值稳定性。

~~~python
from src.endpoints import coefficients,lp
c = coefficients(3,scale_log=0,normalized_total=False)
print(c['small'], c['back'], c['v1'], c['v0'])
print(lp('1e-12','small'), lp('1e-12','back'))
~~~

### 已完成的单色补充

一般颜色的 \(V_{0,3}\) 仍不完整。项目另由独立的全角度计算取得 \(C_F(T_Fn_f)^2\) 投影。该颜色的精确值记录在 results/moments_v0.json 的 leading_nf 第三项，数值交叉检验见 [endpoints_ps.md](endpoints_ps.md)。results/endpoints.json 的空值专指本因子化程序没有给出相应接触项。
