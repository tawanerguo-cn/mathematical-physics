# 两条胶子硬腿的带权包容检验

采用 [v11 的单面约定](v11recoil.md)，\(b=-\epsilon,\ h=1+b,\ k=e^{-\gamma_E b}/\Gamma(1+b)\)，\(F=C_F,\ A=C_A,\ f=T_F n_f=n_f/2\)。这里只用 \(H\to gg\) 的有效算符作两硬腿检验，除以它自己的 CDR Born 率，取单位质量、\(\mu=1,\ a=\alpha_s/(2\pi)\)。不改变电磁流 EEC 的归一化，也没有把 Higgs 衰变加进矢量单态。

## 从树到带权积分

在 \(gq\bar q\) 中取 \(x=s_{q\bar q},y=s_{gq},z=s_{g\bar q}\)，在 \(ggg\) 中任意分派，\(x+y+z=1\)。本节 \(z\) 只是一条边。引入
\[
 I[P]=\int_{x,y,z>0}dx\,dy\,dz\,\delta(1-x-y-z)(xyz)^b P.
\]
复用 [hep-ph/0502110](https://arxiv.org/pdf/hep-ph/0502110) 式 (3.2)、(4.2)–(4.3)、(4.8)–(4.9) 中求和后的全维振幅。Born 的 \(1/2!\) 和三胶子的 \(1/3!\) 均已计入。约掉 \(\lambda^2(N_c^2-1)\) 后 Born 为 \(h/4\)，三体相空间相对两体与 \(g_s^2/a\) 合成 \(k/2\) 乘 I。由此三胶子和夸克对的无色核依次为
\[
 G=\frac13\left[2\sum_{\rm cyc}\left(\frac{x}{yz}+\frac{xy}{z}\right)+12-\frac4h\right],
 \qquad D=\frac2x\left[(y+z)^2-\frac{2yz}{h}\right].
\]
例如 \(x\to0\) 时 \(xD\to 2[1-2y(1-y)/h]\)，因子 2 来自两条可劈裂的 Born 胶子腿。三腿色守恒给 \(-2{\bf T}_i\cdot{\bf T}_j=C_i+C_j-C_k\)，故每条胶子边为 A，夸克对边为 \(2F-A\)，夸胶边为 A。只在积分后合并等价边，得到
\[
 R=kI[AG+fD],\qquad
 W=kI[3A^2x^bG+f\{(2F-A)x^b+2Ay^b\}D].
\]
W 已含一次实辐射的 k，尚未乘第二次提取的 \(k/b^2\)。若恢复相对硬质量 \(S=P^2/Q^2\)，保持各内部边用 \(P^2\) 归一，R 多出 \(S^b\)，W 多出 \(S^{2b}\)。

每个单项式包括额外边幂在内写成 \(x^iy^jz^l\)，其积分为 \(\Gamma(h+i)\Gamma(h+j)\Gamma(h+l)/\Gamma(3h+i+j+l)\)。先在 \(b>0\) 积分再展开。[脚本](../src/v12gg.py) 的 trees() 依次给 \(b^2 I\) 作用在 \(G,D,x^bG,x^bD,y^bD\) 上的值，physical() 给含 k 且乘过 \(b^2\) 的色列。下表写去掉 \(b^2\) 后的 Laurent 系数，\(Z_j=\zeta(j)\)。

|色列| \(\epsilon^{-2}\) | \(\epsilon^{-1}\) |常数| \(\epsilon^1\) |
|---|---:|---:|---:|---:|
|\(R_A\)|2|11/3|\(73/6-7Z_2\)|\(451/12-77Z_2/6-50Z_3/3\)|
|\(R_f\)|0|−4/3|−14/3|\(-15+14Z_2/3\)|
|\(W_{AA}\)|4|55/6|\(362/9-22Z_2\)|\(8971/54-605Z_2/12-220Z_3/3\)|
|\(W_{Af}\)|0|−2|−26/3|\(-332/9+11Z_2\)|
|\(W_{Ff}\)|0|−4/3|−64/9|\(-868/27+22Z_2/3\)|

[结果表](../results/v12gg.json) 还给出正二次和未合并的单边积分。R 到正二次逐项复现原文 (4.6)、(4.11)。独立数值路径用
\(3xyz\,G=1+x^4+y^4+z^4+4bxyz/h\)，令 \(y=(1-x)v\)，将 \(1/(xyz)\) 与额外边幂都吸收进 Jacobi 权。两变量的剩余多项式各至多四次，三点 Gauss–Jacobi 对其精确。对 \(b=10^{-4}j,\ j=1,\dots,16\) 作 76 位求积并以 15 次多项式外推，按所有列从负二到正二次统计，与解析系数最大绝对差小于 \(7.30\times10^{-30}\)。这是同一树振幅的积分复核，外推差不代表严格误差界。

## 胶子两腿的旧延拓偏差

采用 [v11 的两腿模型定义](v11fff.md) 和 [v10 双面项](v10forest.md)。记 \(q_c,g_c,p_c\) 为 v11inclusive.init() 的三个端点扣除积分，\(d=A g_c+f p_c\)，\(G_0=b^2I[G],D_0=b^2I[D]\)。把 W 用于第一个单软提取后，三胶子态的共线系数为 \(3d\)，夸克对态为 \(2Fq_c+d\)。各自一次投影剥去 k 和色后为 \(2+2bg_c,2bp_c\)。单软再软扣除与独立双软合为 \(-(2A)^2/2\)，混合项正负抵消，分腿双共线留下 \(b^2d^2\)。于是
\[
\begin{aligned}
 b^4RR_{\rm model}={}&kb^2 W+k^2\left[-2A^2+b^2d^2
   +3bdA(G_0-2-2bg_c)+b(2Fq_c+d)f(D_0-2bp_c)\right]\\
 &+\frac{c_\epsilon^2 A}4(A L+2f J)
   +2(A^2 t_{AA}+Af t_{Af}+Ff t_{Ff}).
\end{aligned}
\]
这里 \(c_\epsilon=k\,\mathrm B(h,h)\)，\(L,J\) 采用 v11inclusive.py 的已乘 \(b^2\) 约定，三个 t 依次为 v10sub.json 的 FAA_G、FAf_G、FFf_G 的 remainder，因有两条胶子母腿故乘 2。与 [ibp_insertions.py](../src/ibp_insertions.py) 的 antenna_gg() 中原文 (5.9)–(5.11) 独立包容 RR 比较，用 \(n_f/N_c=2f(A-2F)\) 展色，得
\[
\begin{aligned}
 RR_{\rm model}-RR_{\rm incl}={}&
 \frac{A^2(67/6-2Z_2)-13Af/9-26Ff/9}{\epsilon^2}\\
 &+\frac{A^2(811/18-55Z_2/6-16Z_3)+Af(2Z_2-314/27)+Ff(4Z_2/3-130/27)}
 {\epsilon}+O(1).
\end{aligned}
\]
四极和三极均消失，\(f^2\) 列所有极点差为零。脚本另用包容 RV、VV 核验文献 RR 的极点和。此处差额直接来自实积分，在单位质量上固定。它不能单独决定三条硬边上不同尺度的对数分配。

复算命令为

~~~bash
PYTHONPATH="$PWD/build/lib:$PWD/src" python src/v12gg.py
~~~
