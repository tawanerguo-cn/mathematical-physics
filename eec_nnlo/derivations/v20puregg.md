# Abelian 实图中的两条被测胶子

\(c_j=[\nu^j]\mathrm{GG}\)，已含三种胶子组合，四极为零。此处尚未加其它测量和反项。

| \(z\) | \(c_{-3}\) | \(c_{-2}\) | \(c_{-1}\) | \(c_0\) |
|---|---:|---:|---:|---:|
| [0.25](../results/v20puregg_0.25.json) | 11.27102156 | −132.0865095 | 841.512 ± 0.016 | −3846.30 ± 0.13 |
| [0.50](../results/v20puregg.json) | 9.07119526 | −93.3486862 | 530.596 ± 0.011 | −2198.80 ± 0.15 |
| [0.75](../results/v20puregg_0.75.json) | 13.44377753 | −131.8857655 | 724.772 ± 0.012 | −2966.48 ± 0.17 |

后两列的 ± 表示八个独立扰动 Sobol 均值的标准误，每次 \(2^{17}\) 点，不含系统误差。
三极由硬三体矩直接给出。二极由三维 Gauss 求积与四体表给出，
平滑变换后的 22 和 32 阶网格相差小于 \(2\times10^{-8}\)。未给出严格误差界。

## 原始坐标

未归一夸克列分别为 \((\sqrt A,0),(0,\sqrt B)\)，未测胶子为
\((\sqrt U,\sqrt V)\)，其中 \(A=1-U,\ B=1-V,\ E=1-UV\)。
两条被测胶子的列为 \(\sqrt{\alpha_i}d_i\)，
\(d_i=(\sqrt{t_i},e^{i\phi_i}\sqrt{1-t_i})\)，\(i=0,1\)。
令
\[
 W=|\det(d_0,d_1)|^2,\quad C_i=1-2\sqrt{UVt_i(1-t_i)}\cos\phi_i,\quad
 Z=\frac{EW}{C_0C_1},\quad M=\frac{1-Z}{1-z}.
\]

在 \(Z<z\) 时，取
\(\alpha_0=C_1(M^p-1)/W,\ \alpha_1=C_0(M^{1-p}-1)/W\)，
\(p\in(0,1)\)，总质量平方 \(H=zMC_0C_1/W\)。
以 \(u_i,v_i\) 表示三列胶子各分量的模方，[自旋核](../src/v20purespin.hpp)
\(N=(AB)^2\prod_i u_iv_i\,H_4/192\)，其中 \(H_4\) 为未定标 [Abelian 迹](../src/abel5.py)。
积分密度为
\[
 \frac{3\ln M}{2z^2(1-z)}\frac{N}{H^3}
 \left(\frac{\prod_i u_iv_i}{H^3}\right)^\nu
 dp\prod_{q=U,V,t_0,t_1}\frac{dq}{q(1-q)}
 \frac{d\phi_0d\phi_1}{(2\pi)^2}.
\]
提出 \(U^{\nu-1}V^{\nu-1}\)，余式记为 \(F(U,V)\)。
单共线极限 \(F(U,0)=Q(U)F(0,0),\ F(0,V)=Q(V)F(0,0)\)，
\(Q(t)=1-t+t^2/2\)。局部减去 \(Q(U)Q(V)F(0,0)\)，再补回
\[
 2G_{4,\mathrm{GG}}^{(k=1)}
 \left(\frac1\nu-\frac1{1+\nu}+\frac1{2(2+\nu)}\right)^2 .
\]
软 eikonal 给因子 2，且 \(s_{ab}=1/H\)。
\(G_4\) 取[四体表](../results/v20purefour.json)最高阶网格的 k=1、gg 项。
三极用 [三体矩](../src/v20pure.py) 的 \((8/3)T_{\rm PG}\) 比对。

## 固定角区间

[新坐标](../src/v20puregg_boost.hpp) 按 \(UV/(1-z)\) 以光滑权 \(\chi\) 拆开。
比值小于 0.2 取 1，大于 0.84 取 0，中间令归一化距离为 \(h\)，用 \(1-3h^2+2h^3\)。
从低区减去完整软项。令 \(T_i=t_i(1-t_i)\)，由交换测量腿和电荷共轭，
全角积分中 \(1/(T_0T_1)\) 可换作 \(4/[t_0(T_0+T_1)]\)。

旧列经 \((d_x,d_y)\mapsto(\sqrt E d_x,d_y-\sqrt{UV}d_x)\) 归一后为 \(w_i=(X_i,Y_i)\)，
满足 \(Z=|\det(w_0,w_1)|^2\)。取
\(w_0=(\sqrt t,\sqrt{1-t}e^{i\phi}),\
 w_1=\sqrt{1-Z}\,w_0+\sqrt Z e^{i\psi}w_0^\perp\)。
两方位均匀，\(0<Z<z\)。记
\(P_i=|X_i|^2,\ Q_i=|\sqrt E Y_i+\sqrt{UV}X_i|^2,\ D_i=P_i+Q_i\)。
则 \(t_i=P_i/D_i,\ C_i=E/D_i,\ H=zME/Z\)，实际模方为
\((u_i,v_i)=(P_i,Q_i)(M^{p_i}-1)/Z,\ p_0=p,\ p_1=1-p\)。
两球面元分别乘 \(E/D_i^2\)，剩余测度除去四重对称与方位平均后为
\[
 \frac{E^2}{D_0D_1^2(T_0+T_1)}\frac{dt}{t}dZ.
\]

按 \(t,U\) 大小改为 \((a,ab)\) 或 \((ab,a)\)，三条对数轴为 \((a,b,V)\)，幂斜率 \((2,1,1)\)。
高区保留原坐标，分别处理同侧和异侧测量，用两条斜率 1 的对数轴表示每个
\(t_i\) 到最近端点距离的两倍。[实现](../src/v20puregg.cpp) 对每条轴减去零端值
并补回该值除以 \(r\nu\)，其中 \(r\) 为本轴斜率。
低区减除后 \(V=0\) 面消失，双极只来自 \(t\ll U\to0\)。
高区双极要求 \(UV>1-z\)，两测量各落在相反夹点。
两个双极积分分别只剩 \((Z,V,p)\) 和 \((U,V,p)\)。

[测试](../tests/v20puregg_check.py) 将五列重建成十条边，检查质量和观测角，
再以原始迹计算局部密度。[核验](../results/v20puregg_check.json)覆盖三个角各 12 点，
最大缩放差 \(4.56\times10^{-15}\)。另检查共线边界、截断 \(10^{-40}\) 换为 \(10^{-55}\)、
长双精度与双精度。中点另按旧 \(t_i\) 分成六扇区，见中点 JSON 中的模式 16 与 7。

按项目环境复现时，计算入口依扰动种子增量写入。

```powershell
python src/v20puregg_report.py 14 8 3811 3 7
python src/v20puregg_report.py 14 8 5327 2 10
python src/v20puregg_report.py 14 6 992 2 16
python src/v20puregg_report.py 17 8 19431 2 26
python src/v20puregg_report.py 17 8 4527 2 26 0.25
python src/v20puregg_report.py 17 8 24083 2 26 0.75
python tests/v20puregg_check.py
```