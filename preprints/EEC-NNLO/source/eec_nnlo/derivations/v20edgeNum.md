# \(I=(7,13,15)\) 新重叠有限项 H 的有理级数和独立数值

此处只算 \(x=1\) 射影规范中的 H，没有乘主积分外部因子。两套坐标、三种端点映射的数值给出
\[
 \boxed{H\simeq -0.03612927132666774}.
\]
各组最高阶结果的最大差为 \(4.48\times10^{-17}\)。下文给出的严格截尾界用于有理级数，浮点小数的精度以独立求积的一致性估计。

## 1 从射影规范到有界权重

定义
\[
 \begin{gathered}
 A=1+a,\quad X=A+s,\quad B=1+s,\quad K=A(1+r)+s,\quad
 P=A(1+y+r)+s,\quad S=1+y+r+s,\\
 c=\frac{yr A^2}{P X},\quad q=\frac{ys K}{P X},\qquad
 a_0=\frac{X(B+r)}{B K},\quad a_1=\frac XB,\quad a_m=\frac{X(B+r A)}{B K},\\
 d_i=a_i(1-v)+v,\qquad
 R=\frac{qv d_m^2}{(1+c v)d_0d_1},\qquad
 G(R)=2R-3(1+R)\ln(1+R)+3\operatorname{Li}_2(-R).
 \end{gathered}
\]
目标为
\[
 H=\int_{(0,\infty)^4}\frac{y\,dy\,dr\,ds\,da}{sS^4 K^2 B}
       \int_0^1 \frac{(1+cv)\,dv}{v}\,G(R).
\]
令 \(t=1+s/A\)，取单位变量
\[
 \alpha=\frac{s}{1+s},\quad \beta=\frac a{1+a},\quad
 T=\frac r{t+r},\quad V=\frac y{t+r+y},\quad v=v.
\]
相应的逆变换及 Jacobian 为
\[
 r=\frac{tT}{1-T},\qquad y=\frac{(t+r)V}{1-V},\qquad
 \left|\frac{\partial(s,a,r,y)}{\partial(\alpha,\beta,T,V)}\right|=
 \frac{t(t+r)}{(1-\alpha)^2(1-\beta)^2(1-T)^2(1-V)^2}.
\]
记
\[
 \begin{gathered}
 h=1-\alpha\beta,\quad D=h+\alpha\beta(1-T)(1-V),\quad
 W=1-\alpha\beta T(1-v),\quad J=1-T+T V v,\\
 P_0=1-\beta+(1-\alpha)\beta(1-v),\qquad
 P_1=1-\beta+(1-\alpha)\beta T(1-v).
 \end{gathered}
\]
于是 \(t=h/(1-\alpha),\ d_0=W,\ d_1=P_0/(1-\beta),\ d_m=P_1/(1-\beta),\ 1+cv=J/(1-T)\)，且
\[
 \begin{split}
 R&=\frac{\alpha Vv P_1^2}{(1-\alpha)P_0 W J},\\
 H&=\int_{(0,1)^5}\mathcal M\,\frac{G(R)}R\,d\alpha\,d\beta\,dT\,dV\,dv,\qquad
 \mathcal M=\frac{h(1-\alpha)^2 V^2(1-V)(1-T)P_1^2}{D^4P_0W}.
 \end{split}
\]
这里 \(P_1\le P_0\le h\le W,\ Vv\le J,\ 1-T\le W,\ h\le D\)。故
\[
 0\le R\le \frac\alpha{1-\alpha},\qquad
 0\le\mathcal M\le \left(\frac{1-\alpha}h\right)^2 V^2(1-V)\le V^2(1-V).
\]
[有理点检查](../tests/v20edgeNum_check.py) 对 120 组内点逐一精确核对 \(R,\mathcal M\) 和这两个上界。

## 2 非负级数与精确矩

把 \(Z=R/(1+R)\le\alpha,\ L=-\ln(1-Z)\) 代入
\(\operatorname{Li}_2(-R)=-\operatorname{Li}_2(Z)-L^2/2\)。
由于 \(\operatorname{Li}_2(Z)+L^2/2=\sum_{k\ge1}H_k Z^k/k\)，其中 \(H_k=\sum_{j=1}^k1/j\)，有
\[
 -\frac{G(R)}R=4+3\sum_{n\ge1}b_n Z^n,\qquad
 b_n=\frac1{n+1}+\frac1{(n+1)^2}-\frac{H_n}{n(n+1)} .
\]
由 \(1/(n+1)\le H_n/n\le1\) 得 \(0<b_n\le1/(n+1)\)。因此全核绝对值至多 \(V^2(1-V)[4-3\ln(1-\alpha)]\)，边界均可积。

记
\[
 C=D^4 P_0 W,\qquad Q=\alpha Vv P_1^2,\qquad E=Q+(1-\alpha)P_0 WJ,\quad Z=Q/E.
\]
有 \(0<C,E\le1\)。设 \(N\ge0,\ M\ge1\)，取有理多项式
\[
 \begin{split}
 \mathcal P_{N,M}={}&h P_1^2\sum_{i=0}^{M-1}(1-C)^i\\
 &\times\left[4+3\sum_{n=1}^N b_n Q^n\sum_{k=0}^{M-1}
   \binom{k+n-1}{k}(1-E)^k\right].
 \end{split}
\]
定义线性泛函 \(\mathcal B\)，作用在 \(\alpha^i\beta^j T^k V^l v^m\) 上给出
\[
 \mathcal B_{ijklm}=
 \frac{2}{(i+1)(i+2)(i+3)(j+1)(k+1)(k+2)(l+3)(l+4)(m+1)} .
\]
这是乘回 \((1-\alpha)^2 V^2(1-V)(1-T)\) 的五个 Beta 矩。逐层展开几何级数与负二项级数，每项在实立方上非负，可用单调收敛换序，得到纯有理数表示
\[
 -H=\lim_{N,M\longrightarrow\infty} B_{N,M},\qquad
 B_{N,M}=\mathcal B[\mathcal P_{N,M}] .
\]
[精确计算](../src/v20edgeNum.py) 的 beta_prefix 逐项收缩矩，前几项为
\[
 B_{0,1}=\frac{259}{12960},\qquad
 B_{1,2}=\frac{3627170510470286675557}{140332168714350412800000},\qquad
 B_{2,2}=\frac{852629943059510227972724599}{32942808207091302184304640000}.
\]

## 3 严格截尾界

任取有理数 \(0<\tau\le1\)，置 \(H_0=0\)。下式由程序的 beta_bound 直接求值。
\[
 0\le -H-B_{N,M}\le
 \frac1{8(N+1)^2}+\frac{\tau}{4}(4+3H_N)
  +\frac7{12}\left[\frac1{1+M\tau^6}+\frac{N}{M\tau^4}\right].
\]
证明分三步。

1. 对 \(n>N\) 利用 \(Z^n\le\alpha^n\) 和 \(\int_0^1[(1-\alpha)/(1-\alpha\beta)]^2d\beta=1-\alpha\)。被舍去的和至多
\[
 \frac14\sum_{n>N}\frac1{(n+1)^2(n+2)}\le\frac1{8(N+1)^2}.
\]
2. 对 \(n\le N\)，若 \(\alpha,\beta,T\) 任一大于 \(1-\tau\)，该区域三维体积至多 \(3\tau\)。核上界为 \((4+3H_N)V^2(1-V)\)，积分给出第二项。
3. 余区 \(C\ge\tau^6,\ E\ge\tau^4\)。几何级数相对尾界 \((1-C)^M\le(1+M\tau^6)^{-1}\)。把负二项系数乘 \(E^n\) 后，归一分布的均值为 \(n(1-E)/E\)，故 \(k\ge M\) 的相对尾界至多 \(N/(M\tau^4)\)。两者相加再乘上全核的积分上界 \(7/12\) 即得结论。

例如取 \(\tau=(N+1)^{-3},\ M=(N+1)^{20}\)，右端趋于零。这一选取证明可以用纯有理数控制误差，实际代价偏大。以下高精度估计单独用两套求积计算。

## 4 独立数值与复算

[单线程求值器](../src/v20edgeNum.cpp) 还使用第二套变量。保留 \(\alpha,\beta,v\)，把 \(r,y\) 改写为
\[
 r=\frac{B T}{1-T},\qquad y=\frac{(B+r)V}{1-V}.
\]
此时直接代入原始 \(P,S,K,X,c,q,a_i\) 和 Jacobian，不使用第 1 节的 \(D,W,J,P_0,P_1\)。两套求积均逐轴以 Legendre 节点取矩。映射代码中 \(d>0\) 代表 \(x\mapsto1-(1-x)^d\)，负号代表归一化不完全 Beta 函数 \(I_x(|d|,|d|)\)。它们只改变取样，无截除积分域。对第一套变量，取第 4 节表中的任一映射，变换后的被积函数在可能的奇异面由第 2 节支配式和映射 Jacobian 连续延拓。因而张量 Gauss 和由多项式稠密性和权重正性收敛。

二对数在 \(R\le1\) 时置 \(u=\ln(1+R)\)，使用
\[
 -\operatorname{Li}_2(1-e^u)=u+\frac{u^2}{4}
 +\sum_{k\ge1}\frac{B_{2k}}{(2k+1)!}u^{2k+1}.
\]
\(R>1\) 时用倒数反射后同样有 \(u\le\ln2\)。截到 \(B_{22}\) 后，即使除以 R，二对数余项仍小于
\(2\zeta(24)[\ln2/(2\pi)]^{24}/[25(1-(\ln2/(2\pi))^2)]\)。
[独立检查](../results/v20edgeNum_check.json) 用 mpmath 在 65 位精度直接计算 \(\operatorname{Li}_2(-R)\)，120 个事件上与 long double 核相比最大缩放差 \(2.25\times10^{-19}\) 以内。

[数值表](../results/v20edgeNum.json) 的节点由 40 位 mpmath 生成，逐项计算用 long double 和补偿求和。表中阶数为每个方向的节点数。

| 变量 | 映射 | 最高阶 | H | 与前一阶的绝对差 |
|---|---|---:|---:|---:|
| 原式 | −3, −3, −3, −3, −3 | 24 | −0.0361292713266677804 | \(4.41\times10^{-14}\) |
| 有界式 | 3, 3, 3, −3, −3 | 24 | −0.0361292713266677495 | \(3.33\times10^{-16}\) |
| 有界式 | 4, 4, 4, −4, −4 | 28 | −0.0361292713266677356 | \(1.08\times10^{-17}\) |

前两行上一阶为 20，第三行为 24。收敛性比较和核的精度检查不能给整个浮点积分的严格误差半径。项目根目录中设置好 PYTHONPATH 后运行 python src/v20edgeNum.py 和 python tests/v20edgeNum_check.py 即可复现。
