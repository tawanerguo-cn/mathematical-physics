# 单电荷远场能量与平面常数的数值核对

平面最优轮廓贡献的导数能为 $D(\infty)=1$，扣除对数发散后的 Zeeman 项为 $Z(\infty)=-2.621787157718\ldots$。两项相加给出 $h(\infty)=-1.621787157718\ldots$。远场只计 Zeeman 项时，能量立方归一化后的常数会降低 $3$，恰好得到 Lejnell、Karlhede 与 Sondhi 式 (24) 的数值。

下面分别核对[一维远场问题](../../复核/远场一维变分问题的解.md)、[平面归一化](../../单电荷对数首项查新.md)和[试探行列式的有限轨道估计](../../复核/按远场最优衰减截尾的微观上界.md)。这些计算只检验公式和样本，不能证明[单电荷常数项](../../单电荷常数项选题.md)对完整多体谱底成立。

## 分开积分两项能量

[远场表](tail.csv)取 $u=M\tau$ 的八个值，含两个端点、超几何参数的重根 $u=\beta/4$ 和截断尺度相等的 $u=1$，其中 $\beta=\sqrt{\pi/8}$。对 $0<u\le\infty$，置 $a=\min(1,1/u)$、$c=\beta\max(1,1/u)$。用 $t=\log y$、$q=c\,dp/dy$ 把远场方程写成
$$
 \frac{dp}{dt}=\frac{e^t q}{c},\qquad
 \frac{dq}{dt}=\frac{p}{(1+ae^t)^2}.
$$
在 $y=10^{10}/a$ 取 $(p,q)=(1,0)$，平面上改在 $y=256$ 取同一初值。向内积分到 $t=-36$，再把该处的 $p$ 归一为一。程序沿同一条数值解独立累积
$$
 D=\int\frac{e^t q^2}{c}\,dt,\qquad
 Z=\int\frac{p^2}{(1+ae^t)^2}\,dt-36 .
$$
两式均按从内到外的方向计，减去的 $36$ 来自 $-36<t<0$。$u=0$ 时直接对常数轮廓积分。

在 $y=0.001,0.05,0.5,1,5,30$ 上，数值解与超几何函数或 $zK_1(z)$ 的最大绝对差小于 $7\times10^{-14}$。八组 $D+Z$ 与解析值 $h$ 的最大绝对差小于 $6\times10^{-13}$。另用[远场解式 (4)](../../复核/远场一维变分问题的解.md)的正项级数核对有限 $u>0$ 时的 $D$。取 $\mu=u/\beta$，前 $N=32768$ 项以后的余和由递减函数的上下积分夹住，两界分别为 $\mu/[k(k+1)+\mu]$，其中 $k=N+1,N$。这些误差是本次复算中观察到的差值，未作区间算术认证。

## 式 (24) 在相同能量单位下给出什么常数

[平面表](plane.csv)先用单位尺度核心密度 $1/[\pi(1+r^2)^2]$ 的 Fourier 变换 $xK_1(x)$ 核对
$$
 U_1=\frac1{2\sqrt2}\int_0^\infty (xK_1(x))^2\,dx
 =\frac{3\pi^2}{64\sqrt2},\qquad
 \lambda_*=(U_1/2)^{1/3},\qquad C_1=\frac{(3\pi)^{4/3}}{32}.
$$
令 $H=\log(1/\tau)$。平面上 $L=H/3$，$\log\Omega=L+\tfrac23\log L$，而 $C_1^3=9\lambda_*^6$。将选题中的表达式换成 $e_1^3/(C_1^3\tau)$，减去 $H+2\log H$ 后的常数为
$$
 c_0=-2\log3+3\bigl(h(\infty)-2\log\lambda_*\bigr)
 \approx-3.441522462825711 .
$$

对照 [Lejnell、Karlhede 与 Sondhi 的原文出处](../../单电荷常数项选题.md)所引的 cond-mat/9809267v1 第 4–5 页式 (20)–(24)。取 $\nu_{\rm FM}=1$、$\tilde g=\tau$，把原文的 $\beta$ 改记为 $b$，以免和远场导数系数混淆。原文的参数为
$$
 \alpha=4,\quad b=\frac{3\pi^2}{128},\quad
 \delta=\sqrt{\frac{\pi}{32}}\,e^{-1-2\gamma_{\rm E}},\quad
 c_{\rm LKS}=\frac{2\alpha}{3b}\left(\frac{\delta}{e}\right)^{3/2},\quad
 A_{\rm LKS}=3(\alpha/3)^{1/3}(b/2)^{2/3}.
$$
记 $X=\log(c_{\rm LKS}/\sqrt\tau)$。式 (24) 扣除 $\sqrt{\pi/32}$ 后为
$$
 A_{\rm LKS}(\tau X)^{1/3}
 \left[1+\frac{\log X}{3X}+\frac1{2X}
 +O\!\left(\frac{(\log X)^2}{X^2}\right)\right].
$$
因 $A_{\rm LKS}^3=2C_1^3$，取立方再除以 $C_1^3\tau$ 得 $2X+2\log X+3+o(1)$。减去相同的 $H+2\log H$，剩下
$$
 c_{0,\rm LKS}=2\log c_{\rm LKS}-2\log2+3
 \approx-6.441522462825711 .
$$
把数值积分得到的 $Z(\infty)$ 单独代入 $c_0$ 中 $h(\infty)$ 的位置，所得值与 $c_{0,\rm LKS}$ 相差约 $3\times10^{-12}$。因此两式的常数差与导数能的贡献 $3D(\infty)$ 一致。

## 有限轨道上的两条界

[轨道表](orbitals.csv)取 $m=512,4096,32768$ 与 $u=1/4,1,16$ 的九种组合。令 $\tau=u/(m+1)$、$\lambda=\lambda_*$，按[微观上界式 (4)](../../复核/按远场最优衰减截尾的微观上界.md)构造轨道。测试用的紧支撑轮廓为
$$
 x=\min(1,\max(0,y-1/4)),\qquad f(y)=(1-x)^3(1+3x+6x^2).
$$
式 (5) 左右两边同时乘回 $B$，即比较 $\sum_l t_l^k$ 和对应积分。$k=1,2$ 的绝对误差分别小于 $0.479,0.495$，均小于左右端点和给出的界 $1$。

再把 $J_-$ 作用于每个已占据旋量，向下一个未占据旋量投影，取模平方后求和得到 $E_-$。程序同时用式 (9) 的加权差分重算这个量，核对去掉权重后的求和恒等式，并逐组检验式 (10)
$$
 \underbrace{a(E_-/B-1)}_{\text{J\_minus\_scaled}}
 \le \underbrace{\sum_{l=0}^{m-2}
 \frac{[f(y_{l+1})-f(y_l)]^2}{y_{l+1}-y_l}}_{\text{grid\_integral}}
 \le \int_0^\infty |f'|^2\,dy=\frac{10}{7}.
$$

## 复算

在本目录运行 [single_tail.py](single_tail.py)。默认只读复算三表，浮点绝对容差为 $10^{-10}$。加 `--write` 会重建并回读三表。脚本复用 [check.py](../check.py) 的表格读写函数，运行时无需联网或读取论文。实测环境为 Python 3.12.12、NumPy 2.4.1、SciPy 1.17.0、mpmath 1.3.0。

```powershell
python -X utf8 -B .\single_tail.py
```
