# 混合硬腿的独立包容检验

用 [hep-ph/0501291](https://arxiv.org/pdf/hep-ph/0501291) 的 \(\tilde\chi\to\tilde g g\) 做第三种辅助衰变，只保留原文定义的 QCD 修正。它给一条伴随表示费米子腿和一条胶子腿。这里要检验的是 [两腿组装](../src/v12pair.py) 中混合自旋的项是否等于两种同类硬腿贡献的平均。这个辅助过程有单一硬尺度，无法检验三条独立硬边同时存在时可能多出的项。

## 三体树的直接积分

沿用 [两胶子检验](v12gg.md) 的 \(I,k,h,b,F,A,f\) 和 \(a=\alpha_s/(2\pi)\)。设 \(S=P^2/Q^2,\ L=\ln S,\ X=S^b\)，内部三条边 \(x,y,z\) 分别为 \(s_{34},s_{13},s_{14}\) 除以 \(P^2\)，1 是 gluino。原文式 (3.2) 的 Born 率去掉耦合、色简并与质量量纲后为 \(4h\)。用 (4.2)–(4.3)、(4.8)–(4.9)，包括两个末态胶子的 \(1/2!\) 和相空间相对因子 \(k/2\)，得到
\[
\begin{aligned}
 G&=\frac{z}{xy}+\frac{y}{xz}+\frac{h}{2}\left(\frac{x}{y}+\frac{x}{z}+y+z\right)
   +\frac{yz}{x}+3-\frac1h,\\
 D&=\frac{(y+z)^2-2yz/h}{x}+y+z .
\end{aligned}
\]
记 \(R_G=k I[G],R_D=k I[D]\)，带下标 x 或 y 时在 I 内加相应的 \(x^b\) 或 \(y^b\)。三条伴随腿之间的 \(-2{\bf T}_i\cdot{\bf T}_j\) 都是 A，但 G 只在 \(y,z\) 交换下不变。次级夸克对仍在基本表示。于是
\[
 R=X(A R_G+fR_D),\qquad
 W=X^2\{A^2(R_{Gx}+2R_{Gy})+f[(2F-A)R_{Dx}+2A R_{Dy}]\}.
\]
单项式用 Dirichlet 积分求得。[结果表](../results/v12gluino.json) 含单位质量的 R、W 以及各单边到 \(\epsilon^2\) 的展开。R 逐项复现原文 (4.6)、(4.11)，W 的前三项为
\[
 W(1)=\frac{4A^2}{\epsilon^2}
 +\frac{25A^2/3-Af-2Ff/3}{\epsilon}
 +A^2(334/9-22\zeta_2)-4Af-26Ff/9+O(\epsilon).
\]

## 任意尺度下的两个极点组合

取 \(d=Ag_c+fp_c\)，\(q_c,g_c,p_c\) 见 [v11](v11recoil.md)。极点组装的下标沿用三硬腿问题，在此辅助衰变上实际粒子数少一。
\[
 I_3=\frac{k}{b^2}[2AX+b(Aq_c+d)],\qquad
 I_4R=\frac{kW}{b^2}+\frac{kX}{b}
 [(Aq_c+2d)A R_G+(A+2F)q_cfR_D].
\]
从原文 (3.3)、(5.1)–(5.2)、(5.8)–(5.9) 录入 \(V_1,RV_1,RR_1\) 的单位质量系数。令 \(\beta=(11A-4f)/3\)，取
\[
\begin{aligned}
 D_r&=X^2RR_1-I_4R+I_3^2/2,\\
 D_v&=X^2RV_1+\frac{\beta}{2b}(1-X)R+I_4R-I_3(XV_1+I_3).
\end{aligned}
\]
这里随 R 的项恢复实辐射多出的那次耦合重整化。有效耦合重整化在 RV 和 \(I_3V\) 的尺度转换中共同出现，差额正比于 \((1-X)(R-I_3)/b\)。因 \(R-I_3\) 正规，此差额只影响有限项。

把比较对象定义为
\(\overline D_i=[D_i^{q\bar q}|_{F=A}+D_i^{gg}]/2\)。
第二项的 F 保持原值，因它标记次级夸克腿。独立计算得
\[
 D_r-\overline D_r=\frac{A^2}{\epsilon}
 \left(\frac{13}{16}-\frac{3\zeta_2}{4}+\frac{\zeta_3}{2}\right)+O(1),
 \qquad D_v-\overline D_v=O(1).
\]
这是对任意 L 成立的多项式恒等式。双实差额可单独从 [同味天线](../src/v5cp.py) 核验。两条基本表示硬腿的交换项为 \(8F(F-A/2)\mathcal C_4^0\)，其一半在 \(F=A\) 时为 \(2A^2\mathcal C_4^0\)。由 \(\mathcal C_4^0=( -13/16+\pi^2/8-\zeta_3/2)/(2\epsilon)+O(1)\) 得到上述差额的反号。原文第 10 页脚注 1 说明 QCD 子集排除了三 gluino 加一胶子的末态。因此要在平均值中扣掉这份交换项。扣后 \(D_r,D_v\) 的四极至一极差均逐色为零。物理矢量流需要保留其同味交换。

[脚本](../src/v12gluino.py) 另核对 D30、D40 的已有录入。复算命令为

~~~bash
PYTHONPATH="$PWD/build/lib:$PWD/src" python src/v12gluino.py
~~~
