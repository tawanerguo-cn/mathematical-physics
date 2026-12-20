# FAf 的 PS 单软反项改用未测初级腿调节

这里仍以 \(H_4=1\) 记各边，1 为测得的初级腿，2 为未测的初级腿，3、4 为次级对。每种测量都按此顺序重标号。沿用 [原单软反项](v20nasoft.md) 的 Born 归一、每单位 z 密度和四个 PS 对的总计数。现在调节因子改为
\[
 (h_{2g})^\delta u^\nu,\qquad u=h_{34},\quad h_{ij}=2p_i\cdot p_j/H_4 .
\]
仍先取 \(\delta\) 的 Laurent 系数，再对 \(\nu\) 取有限部。本页仅替换 PS。

## 光状调节向量

将原式胶子调节量中的 K 改为 \(V=p_2+\eta P\)，其中 \(P=\sum_{i=1}^4 p_i\)。记 \(x_i=2P\cdot p_i,\ \mathcal A_i=2V\cdot p_i\)，则 \(\mathcal A_2=\eta x_2,\ \mathcal A_i=h_{2i}+\eta x_i\)（\(i\ne2\)），\(V^2=\eta x_2+\eta^2\)。胶子积分的二对数自变量随之改为 \(1-V^2 h_{ij}/(\mathcal A_i\mathcal A_j)\)。在固定一般硬点，先取色和，各共线轴的主导 \(d\theta/\theta\) 项已由 \(\sum_j c_{ij}=0\) 消去。指数在任一轴的值仅依赖该轴上的动量比，其余的角差至少给一次 \(\theta\)。调节量趋于光状时，轴 2 附近各次对数由 \(1+|\ln\theta|\) 的幂控制。因此在正 \(\delta\) 提取径向极点后可以对剩余角积分取光状极限。

对于 \(i,2\) 对，\(\operatorname{Li}_2\) 的自变量趋零。两个对数项合为
\[
 \ln h_{i2}\ln(\mathcal A_i\mathcal A_2)+
 \tfrac12\ln^2(\mathcal A_i/\mathcal A_2)
 =\tfrac32\ln^2 h_{i2}+\tfrac12\ln^2\mathcal A_2+O(\eta|\ln\eta|).
\]
第二项在所有接到 2 的边求和后消失。其余三对的二对数都趋于 \(\zeta_2\)，系数之和也为零。写
\[
 s=\ln h_{12},\ m=\ln h_{13},\ n=\ln h_{14},\ k=\ln h_{23},\ l=\ln h_{24},\ L=\ln u.
\]
折入全部偶极系数后，
\[
 \boxed{\begin{aligned}
 \mathcal E_{-1}&=-2(s+L)+m+n+k+l,\\
 \mathcal E_0&=-s^2+\tfrac12(k+l)^2+\tfrac12s(m+n-k-l)
                +\tfrac12(mk+nl)-L(k+l).
 \end{aligned}}
\]
故 \(\delta^{-1}\) 一行与原调节完全相同。两行均至多一次显含 L，\(\nu^{-3}\) 为零。

## 圆周投影和质量极点

使用 [原 PS 变量和子区间](v20nasoft.md)。其中 \(m,n\) 是 \(\ln(A\xi_1),\ln[A(1-\xi_1)]\)，\(k,l\) 是 \(\ln(B\xi_2),\ln[B(1-\xi_2)]\)。每个对数仍为仿射余弦的对数，故混合乘积也可由原 \(Y_n\) 公式求出，只需换入两个相应的平均对数和 Fourier 比。现在 \(G_n(v)\) 的变量可为正，达到 1 时用
\[
 G_n(1)=\frac1n\sum_{j=1}^n\frac1j .
\]
这也适用于零质量面。由于 \(\operatorname{Li}_2(v)\) 和 \(G_n(v)\) 在 1 附近的连续模均至多 \(C|1-v|(1+|\ln(1-v)|)\)，原质量差商的可积性保持。更具体地，在小径向参数 h 下各 Fourier 比随 h 的变化一致为 \(O(h)\)。因此对应的差除以 h 至多额外增加一个 \(|\ln h|\)。使用原文中 \(d>2\) 的端点映射和 Legendre 多项式矩，仍得到逐系数收敛的开角级数。

取 \(a=\ln A,\ b=\ln B,\ X=\ln[\xi(1-\xi)],\ Y=\ln\xi\ln(1-\xi)\)。在质量面 \(\xi_1=\xi_2=\xi\) 时，
\[
 \mathcal E_0=-s^2+2b^2+s(a-b)+ab+\tfrac12(a+5b)X+X^2-Y-L(2b+X).
\]
用 \(P_f(\xi)=1-2\xi(1-\xi)\) 取矩，有 \(\int P_f (X^2-Y)\,d\xi=83/18-\pi^2/9\)。于是两行乘三体 PS Born 测量后的极点密度是
\[
 \begin{array}{c|cc}
 &\nu^{-2}&\nu^{-1}\\\hline
 \delta^{-1}&4/3&4(a+b-s)/3-26/9\\
 \delta^0&4b/3-13/9&
 2[-s^2+2b^2+s(a-b)+ab]/3-13(a+5b)/18+83/18-\pi^2/9 .
 \end{array}
\]

## 实算及接口

[半角结果](../results/v20nasoft_v.json) 取 50 阶、端点映射次数 4，提出 \(a_s^3 C_F C_A T_F n_f,\ a_s=\alpha_s/(2\pi)\)。

| 幂次 | \(\nu^{-3}\) | \(\nu^{-2}\) | \(\nu^{-1}\) | \(\nu^0\) |
|---|---:|---:|---:|---:|
| \(\delta^{-1}\) | 0 | 4.5355976283 | −29.0673810218 | 101.54627331 |
| \(\delta^0\) | 0 | −14.5336905109 | 87.1730042774 | −289.45785990 |

44 到 50 阶间两行有限项分别变化约 \(1.25\times10^{-8}\)、\(2.56\times10^{-8}\)。这些差值尚未给出严格尾界。[独立检查](../results/v20nasoft_v_check.json) 包括三组正质量调节向量取极限、直接以 v4b 原迹在三个圆周上求积，以及三体树的极点。圆周与光状极限的最大缩放差均低于 \(10^{-14}\)，质量极点低于 \(4\times 10^{-12}\)。旧、新 \(\delta^{-1}\) 行四个系数的最大绝对差为 \(4.3\times10^{-14}\)。

[程序](../src/v20nasoft_v.py) 的 evaluate(z,n,degree) 直接返回表中两行四列。运行 python src/v20nasoft_v.py --archive 重建半角表。运行 [核对程序](../tests/v20nasoft_v_check.py) 时也需要原 results/v20nasoft.json。新表的 `samples[-1]["PS"]` 和原表的 `samples[-1]["values"]["PS"]` 分别给出两种调节下的 50 阶结果。
