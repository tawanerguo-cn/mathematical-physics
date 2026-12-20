# 物理角的三体簇母函数只需一个零平衡 Gauss 核

本节使用[至多二次的径向方程](v20rpair_cubic.md)。它在给定其余角和 Schwinger 坐标后，把原来两层外尺度和一层径向取系数合并为一个紧区间积分。整个推导从整数系数出发，无需为奇异的 Euler 权假设一个并不存在的共同收敛带。

记 \(b=-\epsilon,\ \eta=3+2b,\ J=3+4b\)。用
\[
 \mathcal Z(z,b)=\sum_{N\ge1} Z_N(b)z^N
\]
表示已经按物理角 \(z\) 反演的三体簇支，物理谱要乘 \(z^{-3+2b}\)。另令
\[
 \mathcal R=\frac{p(\xi)}{\xi h(\xi)},\qquad
 h=DT,\quad p=Q_2,\quad \Lambda=p-\xi h,\qquad
 V(\xi)=\frac{\xi h}{\Lambda}=\frac1{\mathcal R-1}.
\]
\(p,\Lambda\) 至多二次，\(h\) 至多一次，且 \(h(0),p(0)>0\)。令 \(\xi=r(v)\) 为 \(V\) 的局部反函数，\(r(0)=0\)。它是 \(\xi h-v\Lambda=0\) 的小根。再记 \(S=t_2t_3t_4/[\xi(1-\xi)]\)。

以下公式都暂不写 \(d\log(y/(1-y))\)、其余 Schwinger 积分、原迹系数和源微分。为使源作用无歧义，记 \(B(\xi)\) 为上述二次方程推导中的实际有理密度
\[
 \prod_I\frac{Y_I^{d_I}}{\Gamma(d_I)t_{J(I)}^{d_I}}\prod_{mn}t_{J(mn)}^{\mu_{mn}}.
\]
若有剪切则同时计入相应 Jacobian。积分用 \(d\log Y_I\)。对每个归一化源在 \(\mathcal R,D,T\) 中作相应的独立平移，最后取 \(\prod(-\partial_Y)^{\mu}\) 并置零。平移不作用于 \(B\) 或选图参数，移动端点在微分以前也要随源变化。可在第 2 节的固定 \(w\) 区间内完成微分。

## 1　消去外尺度的两次卷积

沿用[三体簇定义](v20rpair.md)中的 \(X_N,A_N,Z_N\)，并取 \(U_P\) 为剥去 \((1+x)^{-J}\) 以后的系数。则
\[
 X_N=\sum_{P=1}^N \frac{(-1)^{N-P}(J)_{N-P}}{(N-P)!}U_P,
 \qquad A_N=B_{\rm E}(N+3b,J)X_N ,
\]
其中 \(B_{\rm E}\) 是 Euler 的 Beta 函数。先由
\(\sum_{N\ge1}Z_N z^N=\sum_{m\ge1}z^m(1-z)^{-m-2b}A_m\)
作三角变换。再把 Beta 函数写成积分并施行 Gauss 的 Euler 变换，得到
\[
 \frac{\mathcal Z(z,b)}{(1-z)^b}
 =
 \sum_{P\ge1} z^P B_{\rm E}(P+3b,J)\,
 {}_2F_1(P+3b,P+3b;P+3b+J;z)U_P .
\]
对正实小参数 \(q\) 先取 \(z=-q\)，以便所有根从正实轴方向出发。于是
\[
 [q^n]\frac{\mathcal Z(-q,b)}{(1+q)^b}
 =
 \frac{(-1)^n\Gamma(J)\Gamma(n+3b)^2}{\Gamma(n+3+7b)}
 \sum_{P=1}^n\frac{U_P}{(n-P)!\Gamma(P+3b)}. \tag{1}
\]

在角坐标仍固定时，未变换的三体簇系数为
\[
 U_P=G_3\frac{\Gamma(P+3b)\Gamma(3-P-b)}{\Gamma(\eta)}
  \operatorname{CT}_\xi
  B(\xi)\frac{(t_2t_3t_4)^{1+b}}{1-\xi}
  D^{-1-b}T^{-3-2b}\mathcal R^{P-3+b}.
\]
在 (1) 中令 \(l=n-P\)。因 \(\mathcal R^{-1}=O(\xi)\) 且 \(P\le0\) 的常数项为零，\(l\) 可扩展到无穷而不会改动任一给定系数。故有限卷积由二项式定理化为
\[
 \Gamma(3-n-b)\mathcal R^{n-3+b}
 \sum_{l\ge0}\frac{(3-n-b)_l}{l!\mathcal R^l}
 =\Gamma(3-n-b)(\mathcal R-1)^{n-3+b}.
\]
这一步把 \(p\) 换成 \(\Lambda\)。反射公式
\((-1)^n\Gamma(3-n-b)=\pi/[\sin(\pi b)\Gamma(n-2+b)]\)
在 \(n=1,2\) 同样成立。所有初值自动包含。

## 2　剩下的 Mellin 乘子就是一个零平衡 Gauss 矩

定义
\[
 \begin{split}
 K_b(w)&=(1-w)^{2b}
 {}_2F_1(3+4b,-2-2b;1+2b;1-w),\\
 C_b&=\frac{\pi G_3\Gamma(J)}{\sin(\pi b)\Gamma(\eta)\Gamma(1+2b)}
 =\frac{e^{-3\gamma_E b}\Gamma(1-b)}
          {2b(1+b)\Gamma(1+2b)} .
 \end{split}
\]
上下参数满足 \((3+4b)+(-2-2b)=1+2b\)。对任意整数 \(n\ge1\)，先用 \(1-w\) 的级数积分，再用 Gauss 求和公式，恰有
\[
 M_n(b)=\int_0^1 w^{n+3b-1}K_b(w)dw
 =\frac{\Gamma(1+2b)\Gamma(n+3b)^2}
 {\Gamma(n-2+b)\Gamma(n+3+7b)}.
\]
例如 \(K_0(w)=1-6w+6w^2\)，故 \(M_1(0)=M_2(0)=0\)。计算完整留数时不能提前把这两项删去。

令
\[
 A(v)=
 \left.\frac{v}{V'(\xi)}
 B(\xi)\frac{S\,\xi^3 D^2}{\Lambda^3}
 \left[\frac{(1-\xi)S D\Lambda}{h^3}\right]^b
 \right|_{\xi=r(v)} .
\]
由 \(v=V(\xi)\) 直接换小圆留数，得到
\[
 [v^n]A(v)=\operatorname{CT}_\xi
 B(\xi) S^{1+b}\xi^{4-n}(1-\xi)^b
 D^{2-n-2b}T^{-n-3b}\Lambda^{n-3+b}.
\]
这正是第 1 节的角系数。因此物理角母函数在固定角坐标下为
\[
 \boxed{\displaystyle
 \mathcal Z(-q,b)= C_b(1+q)^b
 \int_0^1 w^{3b-1} K_b(w) A(qw)\,dw .} \tag{2}
\]
此式只需要解一次低阶代数方程。等价地，用 \(\rho=r(q)\)，换回径向坐标，得到
\[
 \boxed{\displaystyle
 \mathcal Z(-q,b)= C_b (1+q)^b q^{-3b}
 \int_0^\rho
 B(\xi)\frac{S\,\xi^3D^2}{\Lambda^3}
 \left[\frac{\xi^3(1-\xi)S D}{\Lambda^2}\right]^b
 K_b\!\left(\frac{\xi h}{q\Lambda}\right)d\xi .} \tag{3}
\]
在 (2) 的下端，\(A(v)=O(v^{n_0})\)，\(n_0\ge1\)，而 \(K_b\) 只有对数。上端的 \(K_b\) 是 \((1-w)^{2b}\) 乘以正规函数。因此在其它角参数固定且 \(q>0\) 足够小时，这个紧区间积分在 \(b=0\) 附近普通收敛，无需额外的端点有限部。它们推广为整体母函数时，仍按系数与角商的亚纯延拓解读。这里没有主张存在对全部角参数统一的小圆或允许直接把 (3) 沿实轴推进到任意 \(z>0\)。

## 3　对数迭代积分的范围

\(K_b\) 的 Gauss 因子在零阶是次数二的多项式。用参数相邻关系可把两个上参数分别移到 \(1+4b,-2b\)，下参数保持 \(1+2b\)。所得基本函数
\(f(t)={}_2F_1(1+4b,-2b;1+2b;t)\)
的系数比允许逐阶直接展开。对每个 \(k\ge1\)，
\[
 [t^k]f=\frac{-2b}{k}
 \frac{\prod_{j=1}^k(1+4b/j)}
      {\prod_{j=1}^k(1+2b/j)}
 \prod_{j=1}^{k-1}(1-2b/j).
\]
故每个 \(b\) 阶是字母 \(0,1\) 的调和多重对数。相邻关系中的表观 \(b\) 极点须从足够高的阶数展开，或直接按原高斯级数的 \(k=0,1,2\) 三项及 \(k\ge3\) 两段处理。这里的变量是 \(t=1-w\)。

式 (3) 的 \(w=\xi h/(q\Lambda)\) 是有理函数。于是 \(dw/w\)、\(dw/(1-w)\) 的字母都来自 \(\xi,h,\Lambda,\xi h-q\Lambda\) 的根。外面额外的对数来自 \(S,D,1-\xi\) 和有理的原迹密度。对固定正角参数，这些多项式的根只需有理函数和平方根。对式 (3) 再作一次有理权积分，可用部分分式和分部积分逐阶转成普通 GPL。源微分可先把 \(\xi\) 除以 \(\rho\) 换成固定区间再做，避免遗漏活动端点。该结论覆盖全部径向与外尺度积分，剩余 Schwinger 参数和另一观众角的积分仍可能引入新的根式或更高函数。

## 4　独立核验

[有理幂级数检查](../tests/v20rpair_cut_test.py)选取 \((7,15,24)\) 的真实行列式，固定 \(y=5/13\) 及 \(Y_7,Y_{15},Y_{24}=1,2,3\)，得到
\[
 h=192-96\xi,\qquad p=10+179\xi-72\xi^2 .
\]
对 \(b=1/7,2/9,-1/11\) 和四种局部起始幂，先逐阶做原始 \(U_P\) 的常数项及两次物理尺度卷积，再独立地用 \(r=v\Lambda(r)/h(r)\) 迭代构造式 (2) 的移动根，乘以 \(M_n\)。两条路线在同一归一化下至测试阶的 [114 条有理恒等式](../results/v20rpair_cut_test.json)完全相等。起始幂的改变只用于标量核的检查，不是额外计算的物理谱阶。
