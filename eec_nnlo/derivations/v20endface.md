# 正向 Mellin 极点与三圈接触

按 [v20end 的约定](v20end.md)，在 \(\mu=Q\) 用 Born 分母。展开变量为 \(a=\alpha_s/(2\pi)\)，喷注和单粒子硬函数按 \(h=a/2\) 展开，\(b=-\epsilon\)，\(F=T_Fn_f\)。下文 \(V_0\) 表示 \(a^3\delta(z)\) 的系数，\(J_{3q}\) 表示 \(h^3\) 的夸克喷注常数。每个投影均剥离表中注明的色因子。

**留数分解把正向接触化到五个三圈矩。** 其中 \(C_F^2F\) 的最后一项已由[初级四体树与三体一圈合并](v20endface_FFf.md)求出，[该色闭式表](../results/v20endface_FFf.json)给出 \(X,J_{3q},V_0,W\)。本页保留五个矩同时作为输入的通用形式，便于不同切口路线相互核对。记
\[
 X=[\epsilon](K_{3q;3}+K_{3q;4}),\qquad
 R=X-X_{\rm done}.
\]
\(K_{3q;3}\) 是三末态一圈与树图的干涉，\(K_{3q;4}\) 是四末态树图平方。\(X_{\rm done}\) 包括 \(C_F F^2\) 全部，以及 \(C_F^2 F\) 中额外胶子只作用于次级矢量流的三体虚图、四体实图。后者包括新算的[双次级探测实切口](v20endface_ss.md)。\(R\) 还包含初级修正和其它干涉。

[逐色简式](../results/v20endface_contact.json)直接给出相同色单项下的
\[
 \begin{aligned}
 V_0&=V_{\rm before\;X}-X/48=V_{\rm intercept}-R/48,\\
 J_{3q}&=J_{\rm before\;X}-X/3=J_{\rm intercept}-R/3,\\
 W&=W_{\rm intercept}+R.
 \end{aligned}\tag{1}
\]
\(W\) 保留 [v20end 式 (4)](v20end.md) 的旧定义。表中的 remaining_K3_Laurent_targets 是扣除已算部分后余下积分必须给出的 \(\epsilon^{-4},\ldots,\epsilon^0\) 系数。它们约束积分的低阶，不能代替 \([\epsilon]\) 的计算。\(C_FF^2\) 与单态 \(S\) 的 \(R\) 恒为零，其余五色在这张中间表保留独立符号。表中截距一般并非物理接触系数。

## 1　两个有限部的差

取不同末态腿的开角密度 \(E_{\rm open}\)，含 RR、RV、UV 和重整化后 VV，令
\[
 M(\alpha,b)=\int_0^1 dz\,z^\alpha(1-z)^{1-\alpha}E_{\rm open}(z,b).
\]
对固定 \(b\) 作亚纯延拓。动量守恒给
\( M(0,b)={\cal R}_3(b)/2-S_{\rm self}(b) \)，
\(M(1,b)={\cal R}_3(b)/2-{\cal V}_{2,3}(b)/2\)，
其中 \({\cal R}_3\) 是包容率，\({\cal V}_{2,3}\) 是二体纯虚率，\(S_{\rm self}\) 是自关联的能量平方矩。三阶正向领先幂的裸喷注只含 \(z^{-1+nb}\)，\(n=1,2,3\)。其余项在 \(\alpha=0\) 附近对 \(\alpha\) 正则。这里说的是物理切口之和，个别参数化扇区可以有可消奇点。取
\[
 M=\sum_{n=1}^3\frac{A_n(b)}{\alpha+nb}+M_{\rm reg},\qquad
 A_n=\operatorname{Res}_{\alpha=-nb}M .
\]
固定 \(\alpha\) 先取 \([b^0]\) 再取 \(\alpha\) 的 Laurent 常数时，上式三项均无贡献。先取 \(\alpha=0\) 时，每项给出 \([b]A_n/n\)。因而
\[
 V_0=\frac{{\cal R}_3}2-\operatorname{FP}_{\alpha=0}[b^0]M
     =[b^0]S_{\rm self}+\sum_{n=1}^3 [b]A_n/n .\tag{2}
\]
此为恒等式。只要 \(A_n\) 已定义为物理简单极点，就不能把不同扇区单独的高阶极点当成额外匹配常数。

## 2　消去未知的两圈单粒子系数

令 \(u=(1,1)\)，\(H_0=(1/2,0)^T\)。单粒子谱 \(D=ZH\) 已重整化耦合，末态共线奇点保留在 \(Z\)。\(D_{i|n}=D_i(N=3-2n\epsilon,\epsilon)\)。这是因为母粒子分数 \(x\) 既产生能量平方权，又在角度幂中贡献 \(x^{-2n\epsilon}\)。由裸耦合替换得
\[
\begin{aligned}
8S_{\rm self}&=uD_{3|0},\\
8A_1&=K_1[D_{2|1}-(\beta_0/\epsilon)D_{1|1}
        +(\beta_0^2/\epsilon^2-\beta_1/(2\epsilon))H_0],\\
8A_2&=K_2[D_{1|2}-(2\beta_0/\epsilon)H_0],\\
8A_3&=K_3H_0.
\end{aligned}\tag{3}
\]
\(Z_i\) 的递推见 [v20end 第 2 节](v20end.md)。其中 \(Z_1=\gamma_0/\epsilon\)，且 \(K_1(0)=u\gamma_0(3)\)。若 \(d=[\epsilon]H_2(3,\epsilon)\)，则 \(H_{2|1}=H_2(3,0)+\epsilon[d-2\partial_N H_2(3,0)]+\cdots\)。在
\[
 B=[\epsilon^0]S_{\rm self}-[\epsilon]A_1
\]
中 \(d\) 的系数为 \((u\gamma_0-K_1(0))/8=0\)。因此无需知道未因子化自关联的独立有限部。\(H_3(3,0)\) 取自 [SIA 三阶投影](moments_sia.md)，两圈的 \(x^2\ln x\) 矩由同一表另作投影。一圈 \(D_{1|n}\) 在三体能量单纯形上直接作两个 Beta 积分，虚图只进入夸克分量。原始系数源见 [He 等](https://arxiv.org/abs/2503.20441v2)。[程序](../src/v20endface.py)显式保留 \(d_q,d_g\) 到合并步骤，要求它们严格消失。

[留数表](../results/v20endface.json)保存 \(A_1\) 至常数、自关联至单极、\(B\) 的完整解析值，并保存 \(A_2,A_3\) 至 \([b]\)。若外部计算只给 RR、RV 与四体 UV，需同时替换三个量
\[
 A_i^{\rm noVV}=A_i-A_i^{\rm VV},\quad
 B^{\rm noVV}=B+[b]A_2^{\rm VV}/2+[b]A_3^{\rm VV}/3 .
\]
\(A_2^{\rm VV}=K_{2q;2}(C_F r_V-\beta_0/\epsilon)/8\)，\(A_3^{\rm VV}=K_{3q;2}/16\)。\(r_V\) 是以 \(aC_F\) 为单位的一圈二体干涉。由于 \(r_V\) 有二阶极点，重新把 [Guan 等](https://arxiv.org/abs/2408.03019) 的一圈干涉积分至 \([\epsilon^3]K_{2q;2}\)。所有两圈三体树值采用[六色结果](../results/v20k2.json)，其中胶子三个投影还由下一节独立计算。

特别地，\([b]A_3^{\rm noVV}=-X/16\)。因此 \(V_{\rm before\;X}=B^{\rm noVV}+[b]A_2^{\rm noVV}/2\) 完全已知。若写 \(T_i=[\epsilon^2]K_{2i;3}\)，则两圈树在 \([b]A_2\) 中的系数为
\[
 \frac{-25C_F/4+11C_A-4F}{24}T_q+\frac{7 C_F}{96}T_g .
\]
这与式 (1) 的旧 \(W\) 换算相符。三组留数还满足
\[
 \sum_{n=1}^3 n^\ell[b^{-\ell}]A_n/\ell!=c_\ell,\qquad
 [b^j]S_{\rm self}+\sum_{n=1}^3 [b^{j+1}]A_n/n=0\quad(-3\le j<0),
\]
\(c_\ell\) 为三阶小角 \(\ln^\ell z/z\) 系数，\(\ell=0,1,2\)。前式使用了已知重整化要求，作用是核对展开与归一化。

## 3　胶子两圈三粒子树的另一种投影

取 [Catani 与 Grazzini 式 (68) 到 (70)](https://arxiv.org/pdf/hep-ph/9908523#page=17) 的 CDR 自旋平均，\(ggg\) 的六个排列和同粒子因子 \(1/6\) 抵消。令 \(H=1-\epsilon\)，\(x=Yr,\ y=Yv,\ t=1-Y,\ v=1-r\)，\(X=s_{12}/s,\ V=s_{13}/s\)。测量对称性允许把 \(C_FF\) 的核合并成
\[
 H-2+\frac{-3-\epsilon+Y(-2+4/H)}{X}
 +\frac{2[1+x^2-(x+2yt)/H]}{XV}.
\]
单分母项以 [Barnes 公式](v20end.md) 求积。双分母项只保留测量 \(23\)，另两个测量各余一个无尺度横向积分。固定 \(23\) 的方向差为单位向量 \(n\) 后，公共腿的横向积分为
\[
 \int\frac{d^{2H}p}{\pi^H p^2(p-n)^2}
 =\frac{\Gamma(2-H)\Gamma(H-1)^2}{\Gamma(2H-2)}.
\]
剩下两维是 Dirichlet 积分。[独立解析程序](../src/v20endface_gluon.py)得到
\[
 T_g^{C_FF}=\frac{25392731941}{8100000}
 -\frac{2375737\pi^2}{13500}-\frac{7616}{9}\zeta_3-\frac{139\pi^4}{75}.
\]

对 \(C_A F,C_A^2\)，先减出 \(q\to q q'\bar q'\) 去色核的 \(1,-H/2\) 倍，平方分母张量项全部消掉。其余核可写为常数、\(f/X\) 和 \(g\,s^2/(s_{13}s_{23})\)，[代码](../src/v20endface_nonab.py)中 kernels 给出 \(f,g\)。三类积分的权和系数如下，均另乘 \(e^{2\gamma_E\epsilon}\)，积分变量为 \(t,r\)。

| 测量和分母 | 系数 | 权 |
|---|---|---|
| \(12,\ 1/X\) | \(8\Gamma(\epsilon)/\Gamma(H)\) | \(t^{-\epsilon}Y^{2-4\epsilon}(rv)^{1-3\epsilon} f\) |
| \(13,23,\ 1/X\) | \(16\Gamma(-\epsilon)\Gamma(1+\epsilon)/\Gamma(H)^2\) | \(t^{1-3\epsilon}Y^{1-4\epsilon}r^{1-\epsilon}v^{-\epsilon} f\Phi\) |
| \(12,\ s^2/(s_{13}s_{23})\) | \(8\Gamma(1+\epsilon)\Gamma(-\epsilon)^2/[\Gamma(H)\Gamma(-2\epsilon)]\) | \(t^{-1-2\epsilon}Y^{3-4\epsilon}(rv)^{1-2\epsilon}g\) |

\(\Phi={}_2F_1(-2\epsilon,-\epsilon;1-\epsilon;-tv/r)=1+O(\epsilon^2)\)。依次减去 \(f\) 的 \(1/t\) 项、\(f\Phi\) 的 \(1/v\) 项和 \(g\) 在 \(t=0\) 的值，用 Beta 积分恢复。剩余按角点扇区分开后作普通求积，\(\Phi\) 需至三阶。反射 \(r\to1-r\) 时先在有理式中代换，单独保存 \(r\) 与 \(1-r\)，避免小端距在浮点减法中丢失。

[数值结果](../results/v20endface_nonab.json)给 \(T_g^{C_A F}\simeq-1190.15314587558\)，\(T_g^{C_A^2}\simeq3804.51949055264\)。这条路线只把两个数用作对[全解析值](../results/v20k2.json)的核对。双精度阶数变化并非严格误差界。

## 4　复现与调用

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20endface_gluon.py
python src/v20endface_nonab.py
python src/v20endface_ss.py
python src/v20endface.py
python src/v20endface_ss_check.py
python src/v20endface_contact.py
python tests/v20endface_test.py -v
~~~

~~~python
from v20endface import v0, residues
from v20endface_contact import matching, endpoints
import sympy as s
print(matching("FFf"))                        # 剩余量 R_FFf 保持符号
print(matching("FFf", full_cut=s.Symbol("X"))) # 输入该色完整 X
print(endpoints("FAA", remainder=s.Symbol("r"))["v0"])
a = residues("FFA", without_vv=True)
print(v0("FFA", a[2][1], a[3][1], without_vv=True))
~~~

[测试记录](../results/v20endface_test.log)覆盖七色的留数、两种 VV 约定、全切口与剩余量接口、胶子数值核和[新增次级实切口](v20endface_ss.md)。完整开角谱不由这些式子确定。若另按四体树的传播子分组求和，部分分组可能包含相同次级切口。此时应先用未扣除任何三、四体切口的 full_cut 接口累加，避免重计。
