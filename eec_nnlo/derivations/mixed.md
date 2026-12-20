# 混合探测对的全角解析式

这里推导 [bubbles.md](bubbles.md) 的 PS 项，已包含四种初次级标号。最终答案载于 results/ps_hpl.json，采用有理多项式系数与权重不超过四的有限个 GPL 的乘积和。以下逐步说明如何从振幅生成所有系数。未调用 EEC 端点值、矩或数值样本来确定它们。

## 1. 有理化两重积分

沿用 [endpoints_ps.md](endpoints_ps.md) 的 \(K,H,U,A,L,r,C_i,B_i,D_i\)。取 \(s=(K+\sqrt H)/2,\ w=t/s\)。程序以 a 表示积分变量 s。令
\[
 f=\frac{1-w}{1-zw},\quad \rho=zwf,\quad X=1-\rho,\qquad
 t=sw,\quad y=sf,\quad K=s(1+\rho),\quad\sqrt H=sX .
\]
这是因为 \(zt y=s(K-s)\)。二次方程在 \(t,y\) 处为负，在 1 处为 \(1-t-y+zty>0\)，大根满足 \(\max(t,y)<s<1\)。反过来 \(s,w\in(0,1)\) 时剩余对质量平方是 \((1-s)(1-s\rho)>0\)，Jacobian 为 \(sX/(1-zw)\)。所以域恰为开单位正方形。
\[
 A=1-sw,\quad L=1-zsw,\quad U=szwA/L,\quad r=sfL/A,\quad
 c=U/s,\quad Y=1-\rho/c=\frac{(1-z)w(1-s)}{(1-zw)A},\quad
 X-Y=\frac{(1-w)(1-s\rho)}{A}.
\]
定义 \(C=\ln c,R=\ln\rho,g=\ln(sfL)-5/3,\ F=\int_0^1 X\ln(1-Yx)dx/(1-Xx)\)，以 \(0<Y<X<1\) 的实值为准。置
\[
 J=\frac{3s^4w^2 f X}{2(1-zw)L},\quad P_i=JC_i/U,\quad
 Q_i=JB_i/(sX),\qquad d_i=JD_{i-1}.
\]
J 是 \(2t^2 y^2/(Ar)\) 乘 Jacobian 和 \(3/4\)，已计入方位平均和探测权重。带 \(e^{-5\nu/3}\) 但尚未乘 \(\sin(\pi\nu)/\pi\) 的 Mellin 积分依次有 \(\nu^{-1},1,\nu\) 三个系数。代入两个角主积分的级数，得到
\[
\begin{aligned}
 R_0&=P_0+d_0,\\
 T_0&=P_1+d_1+P_0(2C-R)-Q_0 R,\\
 T_1&=P_2+d_2+P_1(2C-R)-Q_1R\\
 &\quad+P_0[C^2-CR+R^2/2+\operatorname{Li}_2(X)-2\operatorname{Li}_2(Y)+F]\\
 &\quad+Q_0[-CR+R^2/2-\operatorname{Li}_2(X)+F],\\
 h_0&=R_0,\quad h_1=T_0+gR_0,\quad h_2=T_1+gT_0+g^2R_0/2 .
\end{aligned}
\]
记 \(H_j=\int_0^1dw\int_0^1ds\,h_j\)。恢复相位和耦合后
\[
 (A_{0,PS},B_{f,PS},C_{ff,PS})=(H_0,\tfrac23 H_1,\tfrac89(H_2-\zeta_2 H_0)).
\]

## 2. 两次 Hermite 约化

纯函数向量为
\(b=(1,C,R,g,C^2,CR,Cg,R^2,Rg,g^2,\operatorname{Li}_2(X),\operatorname{Li}_2(Y),F)\)。
由直接微分，最复杂的一项满足
\[
 dF=-(R-C)dR+R\,d\ln X-C\,d\ln(X-Y)-(R-C)d\ln Y.
\]
其余使用乘积法则及 \(d\operatorname{Li}_2(X)=-R\,d\ln X\)。所有 dlog 参数都形如 \(\sigma(w)\prod_\beta(s-\beta)^{n_\beta}\)，
\(\beta\in\{0,1,1/w,1/(zw),1/\rho\}\)，允许略去与 s,w 无关的非零常数。

src/ps_generate.py 在 \(\mathbb Q(s,w,p)\) 上运算，\(p=i\sqrt{(1-z)/z}\)。对每个有理函数分拆多项式和各极点的主部，回代为零才接受。除简单极点外的项求有理原函数 P，按 \(d(Pb_i)-P\,db_i\) 降权。最后仅剩 91 个状态
\[
 E_{e,i}=\mathrm{CT}_{s=e} b_i\quad(e=0,1),\qquad
 I_{\alpha,i}=\operatorname{Reg}\int_0^1\frac{b_i\,ds}{s-\alpha}.
\]
CT 表示在局部变量及其绝对值对数中取双常数项。Reg 对上下限截断分别取 CT。s 的原函数在端点有限。拆分项发散时须保持同一截断，原积分可积保证所有非有限项最终消掉。

对 w 求导。端点项直接微分。\(I_{\alpha,i}\) 的核给
\(E_{1,i}\,d\ln(1-\alpha)-E_{0,i}\,d\ln(-\alpha)\)。
对于 \(db_i\) 中每一项 \(b_j d\ln[\sigma\prod(s-\beta)^{n_\beta}]\) 还要加
\[
 I_{\alpha,j}d\ln\sigma+\sum_{\beta\ne\alpha}n_\beta
 (I_{\alpha,j}-I_{\beta,j})d\ln(\alpha-\beta).
\]
这来自对移动分母微分并分部积分，再作一次部分分式。恒等为零的差不取 dlog。于是
\[
 d\mathbf v=\sum_{a\in{\cal A}} M_a\mathbf v\,\frac{dw}{w-a},
 \qquad{\cal A}=(0,1,1/z,1+p,1-p).
\]
矩阵共 582 个整数非零元，按纯权重加积分次数严格三角。results/ps_gpl.json 的 connection 每行记录目标、来源、字母序号、整数。沿 w 再用同一 Hermite 算法，剩下边界 P 和简单核 Q，对 \(h_2\) 分别有 465 和 151 项。新积分令最大权重升至四。主积分若单独有负幂，端点乘积须取整个乘积的 CT。代码 jet 按上式递推 \( (w-e)^n\ln^d|w-e| \) 的系数，保留到抵消 P 极点所需的阶数。

在 \(w\to0\) 时 \(C,R=\ln w+\ln z+o(1),\ g=\ln s-5/3+o(1)\)，\(X\to1,\ Y,F\to0\)。故两处 E 的常数项取 \(C=R=\ln z,g=-5/3,\operatorname{Li}_2(X)=\zeta_2\)。远去的极点对 I 无贡献，\(\alpha=0\) 的对数幂积分取 Reg 后为零。\(\alpha=1\) 仅下列为非零
\[
 I_{1,g}=\zeta_2,\quad I_{1,Cg}=I_{1,Rg}=\zeta_2\ln z,\qquad
 I_{1,g^2}=-10\zeta_2/3-2\zeta_3 .
\]
由 \(\int_0^1\ln^k s\,ds/(s-1)=(-1)^{k+1} k!\zeta_{k+1}\) 得到。上述极限对 s 一致至可积对数，因 \(Y=O(w)\)、\(1-sw\) 一致远离零。解即由这些边值乘有限个 \(M_{a_1}\cdots M_{a_k}G(a_1,\ldots,a_k;w)\) 之和。src/ps_gpl.py 另以 Frobenius 级数分段延拓，作为有限字表达式的数值对照。

## 3. 化至固定字母的 HPL

取 \(\xi=1/p=-i\sqrt{z/(1-z)}\)。使用 \(G(\emptyset;x)=1,\ dG(a,\vec b;x)=G(\vec b;x)dx/(x-a)\)，尤其字母 1 的核为 \(1/(x-1)\)。对上节的端点 GPL 沿参数微分，分部积分得
\[
 dG(a_1,\ldots,a_n;1)=\sum_{j=1}^nG(a_1,\ldots,\widehat{a_j},\ldots,a_n;1)
 d\ln\frac{a_{j-1}-a_j}{a_{j+1}-a_j},\quad a_0=1,\ a_{n+1}=0.
\]
相同字母的 dlog 按连续合并消去。因为 \(1/z=1-p^2\)，所有差都只含 \(p,p\pm1\)，在 \(\xi\) 上也只需 \(0,\pm1\)。在 \(\xi=0\)，任一动字母远去，其所在字趋零，固定的 0,1 字用 shuffle 正则化和权重四内多重 zeta 值。例如 \(G(0,0,1,1;1)=\zeta_2^2/10\)。递推生成全部系数，无待定积分常数。

results/ps_hpl.json 依次给出 \(H_0,H_1,H_2\) 的 3、29、105 个非零项。每项格式为 [word,l,m,n,[num,den]]，表示
\[
 \frac{\mathrm{num}(p)}{\mathrm{den}(p)}
  \ln^l z\,\zeta_2^m\zeta_3^n G(\mathrm{word};\xi).
\]
多项式中的 [j,h,k] 代表 \(hp^j/k\)。路径为从零沿负虚轴的直线。无尾零，原点 Taylor 级数和逐段解析延拓都不需要对数选支。反射 \(\xi\mapsto-\xi\) 同时反转所有非零字母的符号，系数对应共轭，物理结果实。src/ps_hpl.py 检查虚部及算术半径，截断误差另以提高阶数和精度检验，未提供统一严格误差界。

## 4. 两端

src/nf2_limits.py 从上述有理系数作 Laurent 展开。小角在 \(\xi=0\) 直接按字递推 Taylor 级数，所有比 \(\xi^{-2}\) 更强的极点相消，用 \(\xi^{-2}=1-1/z\) 恢复常数项。背端记 \(y=1-z\)，最强有理极点为 \(p^{-2}\)，伴随 \(\ln z\) 的项不贡献领先幂。其余含字的组合只需
\[
 G(-1;\xi)+G(1;\xi)=-\ln y,\qquad
 G(0,-1;\xi)+G(0,1;\xi)=-\tfrac12\operatorname{Li}_2(\xi^2)
 =\tfrac12\operatorname{Li}_2(z)+\tfrac14\ln^2 y
\]
以及第一式的 shuffle 平方。PP 和 SS 分别由另两个多对数表达式展开。最后与因子化系数逐项作符号相减，见 results/nf2_limits.json。
