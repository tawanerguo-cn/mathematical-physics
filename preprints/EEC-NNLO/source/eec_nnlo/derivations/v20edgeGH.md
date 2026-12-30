# 重叠主积分的一次项中 \(g_1\) 的精确值

沿用[主积分](v20edgemaster.md)式 (2) 的 \(x=1\) 规范和 \(b=-\epsilon\)。保留公共因子
\(\mathcal P(b)\) 在括号外。令
\[
 \mathrm d\mu =\frac{y\,\mathrm dy\,\mathrm dr\,\mathrm ds\,\mathrm da}
 {s\Sigma^4 K^2 B}\frac{1+c v}{v}\,\mathrm dv,\qquad
 h_1(R)=2R-3(1+R)\log(1+R)+3\operatorname{Li}_2(-R).
\]
所求的两部分为 \(G=\int R(2\log v-L_v)\,\mathrm d\mu\) 和
\(H=\int h_1(R)\,\mathrm d\mu\)。用 \(L_2=\log 2\)，
\(A_4=\operatorname{Li}_4(1/2)\)，得到
\[
\begin{aligned}
 G={}&-\frac{178319}{8640}+\frac{515\pi^2}{2592}
       +\frac{1991\zeta(3)}{270}-\frac{709\pi^4}{3240}
       +40A_4+\frac53(L_2^4-\pi^2L_2^2)
       +30\zeta(5)-\frac{10\pi^2\zeta(3)}9,\\
 H={}&\frac{66125}{6912}+\frac{5093\pi^2}{10368}
       -\frac{679\zeta(3)}{96}-\frac{89\pi^4}{2160}
       -\frac{32A_4}3-\frac49(L_2^4-\pi^2L_2^2)
       +2\zeta(5)-\frac{\pi^2\zeta(3)}{24}.
\end{aligned}
\]
故 \(\int_\Omega W_0g_1=G+H=-0.05906994926172460336857807109215812644\ldots\)。
它在 \(I_*/\mathcal P(b)\) 中乘 \(b\)。\(f_1\) 的有限部以及 \(s=0\) 面另计。
精确表见 [G](../results/v20edgeG.json) 和 [H](../results/v20edgeH.json)。

## 一套同时消去二次根的坐标

令 \(A'=1+a,\ X=A'+s,\ B=1+s,\ K=X+A'r,\ Z=X+A'r v\)，
取五条独立正射线
\[
 1+t=\frac{XK}{aZ},\qquad f=\frac{s}{1+t},\qquad
 g=\frac{A'y}{a(1+t)},\qquad
 l=\frac{A'r v}{X},\qquad j=\frac{Bv}{X(1-v)}.
\]
这里 \(t\) 是新坐标。写 \(A=1+f,\ D=1+g,\ C=1+l,\ J=1+j,\ U=CJ-1\)。
由于 \(t=BU/(ajC)\)，映射在内部可逆，逆式为
\[
 s=f(1+t),\qquad a=\frac{BU}{jCt},\qquad
 v=\frac{jX}{B+jX},\qquad r=\frac{lX}{A'v},\qquad y=\frac{ga(1+t)}{A'}.
\]
在固定 \(s,a\) 时，\((r,v)\mapsto(l,j)\) 的行列式为
\(A'j(B+jX)/(XB)\)。再按上述逆式依次改变其余变量，得到
\[
 \left|\frac{\partial(y,r,s,a,v)}{\partial(t,f,g,l,j)}\right|
 =\frac{a^2(1+t)^2XB}{(A')^2tj(B+jX)} .
\]
代入主积分的 \(R\) 和 \(L_v\) 后有
\[
 \begin{gathered}
 R=\frac{fgtU}{ADCJ},\qquad
 v=\frac{U+jCt}{U+JCt},\qquad 1+cv=\frac{DC}{C+g},\\
 1-e_0v=\frac{AC}{C+f},\qquad
 1-e_1v=\frac{tCJ}{U+JCt},\\
 \frac{\mathrm d\mu}{\mathrm dt\,\mathrm df\,\mathrm dg\,\mathrm dl\,\mathrm dj}
 =
 \frac{gDCt\,[A(1+t)U-lt]}{fU^3(C+g)(C+f+g)^4(1+t)^4(A+ft)^3}.
 \end{gathered}
\]
原式中引出二次根的 \(1+R\) 现在对每个变量分别为一次式之比。
[符号检查](../src/v20edgeGH_check.py)在原变量的有理函数域中验证了这些公式。

## \(H\) 的四次射线积分和末变量

沿用[射线积分](v20jetray.md)的约化法，另引入标记权的形参 \(\tau\)。
向量
\[
 Y=(1,\tau\log(1+R),\tau^2\operatorname{Li}_2(-R))^T
\]
的联络为
\(\mathrm dY=\tau[E_{10}\mathrm d\log(1+R)-E_{21}\mathrm d\log R]Y\)。
所以左行取 \((2R\tau^2,-3(1+R)\tau,3)\) 就给 \(\tau^2 h_1(R)\)。
前四次射线积分各多带一因子 \(\tau\)，在末变量积分前提取 \(\tau^6\)。

先后积分 \(t,j,l\) 时，新根的差中出现
\(f^2+fg+g^2+f+g\)。它的齐次二次部分可通过比值坐标处理。在 \(f<g\)
取 \(f=z\rho,\ g=\rho\)，在 \(g<f\) 交换两者，Jacobian 都为 \(\rho\)。
新多项式成为
\[
 \rho[(1+z)+\rho(1+z+z^2)],\qquad 0<z<1 .
\]
因此 \(\rho\) 仍是一条可线性积分的正射线。四层切向尺度的首项系数都是 1，
所需边界只有通常的多重 zeta 值。

[程序](../src/v20edgeH.py)每层同时约化被积向量和输出行。
若矩阵 \(P\) 的行张成所有输出行及其右乘各留数的闭包，取列选取矩阵 \(Q\)
使 \(PQ=1\)。对每个留数 \(M\)，用精确算术检查
\(P M=(PMQ)P\)，便可用 \(PY,PMQ\) 代替原向量和原联络。
两个区域各剩 22 维，\(1+z+z^2\) 的联络留数都为零。
在[末端 Hermite 约化](../src/v20edgeH_gpl.py)中把有理函数写成全导数与简单极点之和，
对全导数分部积分，对端点乘积保留 Laurent 对数展开的常数项。
二次因子的简单极点系数也精确消去。末端只用 \(0,1,-1\) 三个字母，最高权五。
两区分别给 77 与 70 个非零项，合并得 57 项。用[交错 Euler 和](../src/v20jetone_exact.py)
化简后，\(\operatorname{Li}_5(1/2)\) 等项在两区之间消去。
[归档](../results/v20edgeH.json)保留了逐词有理系数和两个区域的结果。

## \(G\) 只需对数

把上式的 \(\mathrm d\mu\) 乘 \(R\)，再把对数分为四组
\[
\begin{aligned}
 2\log v-L_v={}&2\log(U+jCt)-\log(U+JCt)-3\log D\\
 &-\log t-5\log C-\log J-\log A+3\log(C+g)+\log(C+f).
\end{aligned}
\]
前三项各作一组，其余合成一组。每组只需向量 \((1,\tau\log M)\)，
其中 \(M\) 是该组所含的有理函数乘积。[程序](../src/v20edgeG.py)
逐组选取可线性积分的五条射线。去掉全部对数另得
\(\int R\,\mathrm d\mu=-31/216+5\pi^2/324\)，仅用于复核。

## 复核与复现

* 把 \(H\) 的射线顺序从 \(t,j,l,\rho\) 改成 \(j,t,l,\rho\)，两区闭式分别相等，
  合并的 57 个词及其系数完全一致。用 290 项中点幂级数[直接重算各词](../results/v20edgeH_words.json)，
  数值与闭式相差 \(3.01\times10^{-88}\)。
* 对 \(G\) 的四组及无对数试验，均改用不同首尾变量的积分顺序，
  结果逐组精确相等。
* 另取 \(p=s/A',\ m=as/(A'B),\ z=A'r/K,\ w=A'y/(K+A'y)\)，
  对 \(p/(p+m),z,w,v,m\) 直接做五重 Gauss 求积，保留原来的二次结构。
  各方向用 40 个节点时，\(G,H\) 与闭式之差分别为
  \(5.23\times10^{-9}\) 和 \(7.29\times10^{-9}\)。
  [检查表](../results/v20edgeGH_check.json)列出了四档阶数及对应的差值。
  这些差值是交叉检查，不是误差界。

设置好本专题的 Python 环境后，命令如下。首条命令从 results 读取四层有理联络，
加上 `--refresh` 可从头重算。
闭式接口为 v20edgeH_exact.value() 和 v20edgeG.value()。

```powershell
python src/v20edgeH_exact.py --both
python src/v20edgeG.py
python src/v20edgeGH_check.py
python tests/v20edgeGH.py
```
