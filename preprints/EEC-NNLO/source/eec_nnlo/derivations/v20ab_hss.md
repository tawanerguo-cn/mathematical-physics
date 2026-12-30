# 四体有限干涉的 SS 全角级数

[PP 计算](v20ab_hpp.md)所用的三角有理化还可用于整块次级夸克对测量。SS 的相空间多一个变量，且从未测球面取样时要保留自旋。下面给出七个单位立方上的逐项解析解，证明固定开角时的几何收敛。当前 SS 实算采用长双精度和四倍精度，没有把截断误差与舍入误差合成严格的球半径。

## 1 纵向投影

这次 x、y 是被测次级腿能量。取 \(x=tX,\ y=tY,\ Y=(1-X)/(1-zX)\)，用 \(q=1/(1+\sqrt{1-z}),\ 0<X<q\) 和 \(0<t<1\)。记
\[
 \gamma=zXY,\ d=1-\gamma,\ D=1-zX,\ s=1-t,\ R=1-\gamma t,
 \quad u=\gamma t^2,\quad S=sR .
\]
未测的初级夸克角用 \(r=(1-\cos\theta_1^*)/2\)，星号表示初级对静系，以次级对动量为正轴。则
\[
 a=s_{134}=t(\gamma+dr),\qquad b=s_{234}=t(1-dr),\qquad
 (a+b)^2-4u=t^2 d^2.
\]
同 PP 的三角只需交换 \(S,u\)，即 \(\ln S\) 换为 \(\ln u\) 后放入三角公式。两质量盒仍按 \(R_j=\operatorname{Li}_2(1-j)-\operatorname{Li}_2(1-u/j)+(\ln j-\frac12\ln u)\ln S\) 求值。

记 \(d_i=s_{i3}-s_{i4}\)。在次级对静系让衰变轴沿母粒子飞行方向，取正、负两个方向的平均。一次矩不变，二次矩改成
\[
 D_1=\frac{(a-u)(a+b)-2(1-b)u}{td},\qquad D_2=D_1|_{a\leftrightarrow b},\qquad
 \langle s_{13}s_{23}\rangle_{zz}=\frac{(a-u)(b-u)+D_1D_2}{4}.
\]
平方矩同理。用此投影得到 \(h_{zz}=u\mathcal H_{zz}/16\)，保留[原有的八个函数](../results/v20ab_hzz.json)。记 \(h_{\rm av}\) 为 PP 所用的均匀平均。实际的次级极角余弦为 \((X-Y)/d\)。由于衰变方向中只有二次型，方位积分精确给出
\[
 H_*=\frac{6(1-z)XY}{d^2}h_{\rm av}+
 \left(1-\frac{6(1-z)XY}{d^2}\right)h_{zz}.
\]
[投影程序](../src/v20ab_hzz.py) 对有限形状因子转换中的 Born 项也作同样替换。初算只对 ub12 作了替换，漏掉这一项，在半角得到 \(-1.0306326\)，[旧试算](../results/v20ab_hss_initial.json)仅保留为错误记录。改正后的结果与独立 MCFM 振幅通过逐点检查。

利用两对各自的交换对称性，\(X\) 和 r 各取一半区间，测得
\[
 H_{\rm SS}(z)=\int_0^q dX\int_0^1dt\int_0^{1/2}dr\
 \frac{2t^3 X Y d}{z D}\, H_* .
\]
系数来自 \((xy)^2/2\)、\(td/D\)、\(1/u\) 和两次对称因子。没有额外的零质量单极。

## 2 七个单项式区间

记 \((i,j,k)=(X/q,2r,2t)\) 用于下半区。上半区改为 \(k=2(1-t)\)。表中的 \(p,v,w\) 各自在单位区间。

| 区域 | i | j | k |
|---|---|---|---|
| 下半 0 | p | pv | w |
| 下半 1 | pv | p | w |
| 上半 2 | pv | p | pw |
| 上半 3 | pvw | pv | p |
| 上半 4 | p | pv | pvw |
| 上半 5 | p | pvw | v |
| 上半 6 | pw | pvw | vw |

所有代换的指数矩阵行列式的绝对值为 1，故 Jacobian 为 \(ijk/(pvw)\)，另乘 \(q/4\)。前三个上半区依次对应 \(j\ge i,k\)，\(k\ge j\ge i\) 和 \(i\ge j\ge k\)。最后两个对应 \(j\le ik\) 及 \(ik\le j\le\min(i,k)\)。这也证明各区只在边界重叠。

上述切分同时处理 \(a=t(\gamma+dr)\)、\(a-u=t(\gamma s+dr)\)、\(1-b=s+tdr\)，其它可能为零的因子只是 t 或 \(\gamma\) 乘解析非零因子。[逐项整除检查](../src/v20ab_hval.py) 使用整数残式，将两个投影的全部有理分子和分母分别换为 \((\gamma,r,t)\) 或 \((\gamma,r,1-t)\)。由于 \(\gamma=zXY\) 与 X 只差正解析单位，每个变量的阶由对应指数向量和多项式支撑的最小内积给出。三角另计 \(1/(td)\)，再计总测度与 Jacobian。[全部 112 个三元组](../results/v20ab_hval.json) 均非负，故各系数的表观幂极逐项消失。

若 \(\operatorname{Li}_2(x)\) 的 \(1-x\) 带有零点单项式，先用 \(\zeta_2-\operatorname{Li}_2(1-x)-\ln x\ln(1-x)\) 反射。相邻两个自变量 \(x,1-x\) 不可能在同一单位立方上各有非空零点单项式，否则两者在原点同时为零。其余对数逐项提出单项式的对数。所有区间最后都仅含
\[
 \sum_{|\alpha|\le2}g_\alpha(p,v,w)\,\ln^{\alpha_1}p\ln^{\alpha_2}v\ln^{\alpha_3}w.
\]
剥离后的正解析因子在闭立方上有正下界。由紧性存在 \(\rho>1\)，使 \(g_\alpha\) 在三重 Bernstein 椭圆上全纯。这个证明适用于所有固定开角。实变量的正下界会随 z 接近端点而变小。

## 3 积分与实现

采用 [PP 第 3 节](v20ab_hpp.md)的节点和有理矩 \(M_{ik}\)，改为三个方向的张量积。有限和等于每个解析系数插值多项式的精确积分。若三重椭圆上 \(\sum_\alpha |g_\alpha|\le M\)，由 Chebyshev 系数界和三方向混叠，单区 n 阶余量至多 \(96 M\rho^{-n}/(1-\rho^{-1})^3\)。这是因为三变量系数界为 \(8M\rho^{-i-j-k}\)，普通对数矩的张量积不超过 2，真矩与混叠矩之差不超过 4。这里仅给出存在几何界的证明，未像 PP 那样逐角计算 M。

[求和代码](../src/v20ab_hss.cpp) 各节点只计算一次标量基函数。令 \(m_j\) 为该节点第 j 个对数矩的权重除以无对数权重。若 \(L=\ln f\)，f 的三个单项式指数为 \(\alpha_i\)，则用 \(L+\sum_i\alpha_i(m_{1i}-\ln v_i)\) 替代 L。两个这样的对数相乘时另加 \(\sum_i\alpha_i\beta_i(m_{2i}-m_{1i}^2)\)，即可生成完整二次矩而不显式存储十个系数。[另一种参数化](../src/v20ab_hss.py)在立方上作三个不同的 Möbius 代换，保留原对数矩并吸收 Jacobian。

[长双精度求和](../results/v20ab_hss.json)和[变换后的和](../results/v20ab_hss_mapped.json)均覆盖九角。半角的[四倍精度计算](../results/v20ab_hss_q_mapped.json)给出 \(-1.0504284359852124\)，比先前定质量 L2 的 \(-1.0501205132\) 低约 \(3.08\times10^{-4}\)。[MCFM 独立检查](../tests/v20ab_hss_check.py)在七个区都做了四个方位的完整自旋比较，并另取三个 \(z=0.97\) 点。[十个点](../results/v20ab_hss_check.json)的 \(|\Delta|/(1+|h|)\) 最大值小于 \(1.8\times10^{-31}\)。振幅检查验证解析投影，不能直接认证外层求和精度。

重建符号表依次用 Python 运行 src/v20ab_hzz.py 和 src/v20ab_hval.py。已有系数时，运行 src/v20ab_hss_build.py 生成长双精度库，加 --quad 生成四倍精度库。使用 GNU C++17 和 libquadmath。求和示例为 python src/v20ab_hss.py .5 26 --quad --mapped。
