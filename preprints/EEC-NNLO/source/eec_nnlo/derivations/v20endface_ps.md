# 初级四体树的混合测量

沿用[整色计算](v20endface_FFf.md)的 \(x,y,t,r,U,V,W,S,R,T,H,d\)。这里推导 PS 即 \(q3+q4\)，GS 即 \(g3+g4\)。[33 项表](../results/v20endface_primary33.json)中每项先写为
\[
 f_0(\epsilon)\, x^\alpha y^\beta t^\gamma r^\ell U^a V^b W^c S^{-k}R^i T^j.
\]
选择 \(m=q\) 或 \(g\)，被测次级腿固定为 3，乘 2。用 \(L=i,L'=j\) 表示 \(q\) 测量，\(g\) 测量时二者交换。

## 1　把两个未测方向压成一个 Beta 积分

用 \(2H\) 维横向坐标，令 \(q,g\) 相对 \(K\) 中心的方向差乘 \(\sqrt t\) 后为 \(d_q,d_g\)，次级对的方向差乘 \(\sqrt{t r(1-r)}\) 后为 \(c_0\)。于是
\[
 U=xy |d_q-d_g|^2/t,\quad V=x d_q^2+(x+t)c_0^2,\quad W=t c_0^2,\quad
 R=xr\,|d_q-\sqrt{(1-r)/r}\,c_0|^2
\]
且 \(T\) 由最后一式换 \(q,x\to g,y\)。用 \(\exp(-S)\) 代替形状约束，除以 \(\Gamma(k)\)。以下先取 \(k>0\)。高斯测度中 \(c_0\) 独立，\((d_q,d_g)\) 的协方差乘 2 为
\[
 \begin{pmatrix}1+t/x&1\\1&1+t/y\end{pmatrix}.
\]
在 \(U/(x+y),V/(x+t)\) 上分别引入 \(u/(1-u),v/(1-v)\) 两个 Schwinger 参数。令
\[
 z=\frac{yt}{(x+y)(x+t)},\quad n=\frac t{x+t},\quad D=y(1-v),\quad
 J=\frac{1-u}{1-zuv},\qquad B=1-n+nD .
\]
约去高斯收缩后的公共因子 \(1-v\)，协方差三项为
\[
 L_q=\frac{1-n+nDJ}{(1-n)B},\qquad
 L_g=\frac{D+n(1-n)(1-D)^2J}{DB},\qquad
 L_\times=\frac{1-n(1-D)J}B .
\]
这个变换使 \(J\) 的标量权仅剩 \(J^{H+a-1}(1-J)^{-a-1}/\Gamma(-a)\)。正整数 \(a\) 和零次幂按解析延拓在 \(J=1\) 取导数或取值。

对剩余 \(W^c\) 引入缩放参数 \(h\in[0,1]\)，使 \(c_0\) 的高斯方差变为 \((1-v)h/2\)。则三项协方差分别换成 \(rL_\nu+(1-r)h\)。测量对的两次幂是 \(D_m=L+d\) 和 \(L'\)。按两个相关高斯模平方的矩公式，以 \(s=0,\ldots,L'\) 展开。每个 \(s\) 的系数为
\[
 \frac{\Gamma(H+D_m)\Gamma(H+L')}{\Gamma(H)^2}
 \binom{L'}s\frac{(D_m-s+1)_s}{(H)_s}.
\]
三项协方差对应的幂依次为 \(\lambda=D_m-s,L'-s,2s\)，后两项分别取 \(rL_{\bar m},rL_\times\) 的幂 \(p,q\)。令 \(w=L'+s-p-q,\ \xi=1+\ell+p+q+L-s\)，
\(G=H+c+w,\ X=H+\xi\)。余下的 \(h(1-r)/r\) 在 \(r,h\) 两个 Beta 积分中有 Beta prime 核，具体恒等式为
\[
 \begin{aligned}
 &\int_0^1 dr\,dh\ r^{X-1}(1-r)^{H+w-1}
 \frac{h^{G-1}(1-h)^{-c-1}}{\Gamma(-c)}
 \left(L_m+\frac{h(1-r)}r\right)^\lambda\\
 &\quad=\frac{\Gamma(G)\Gamma(X-\lambda)\Gamma(X+G)}
 {\Gamma(2H+\xi+w)\Gamma(X+G-\lambda)} L_m^\lambda
 {}_2F_1(-\lambda,G;X+G-\lambda;1-1/L_m).
 \end{aligned}
\]
对括号内第二项作 Mellin 变换即可看出 \(\Gamma(H+w+\nu)\) 在两边的 Beta 因子间抵消。

## 2　剩余三维积分

写
\[
 X_0=H+\alpha+i+\mathbf1_{m=q},\quad
 Y_0=H+\beta+j+\mathbf1_{m=g},\quad Z_0=3+\gamma+c-5\epsilon,
 \quad E=X_0+Z_0+b,\quad P=2H+b+c+d+i+j .
\]
把 \(y\) 从 \(D\) 积到 1，除去前节所列系数后得到
\[
 \frac{\Gamma(E)}{\Gamma(E-b)}
 \int_0^1\!dD\,dn\,dJ\;D^{P-1}(1-D)^{E-b-1}n^{Z_0-1}(1-n)^{X_0-1}
 B^a\frac{J^{H+a-1}(1-J)^{-a-1}}{\Gamma(-a)}
 {}_2F_1(P-Y_0-b,E;E-b;1-D).
\]
被积函数还乘 \(L_{\bar m}^p L_\times^q\)、上节的球面 Gauss 因子以及两个二项式系数。总体系数为 \(2e^{3\gamma_E\epsilon}f_0/(H\Gamma(k))\)。全部 Gamma 比值约分后仅余一个公共超越因子
\(e^{3\gamma_E\epsilon}\Gamma(1+2\epsilon)\Gamma(1-4\epsilon)/\Gamma(1-5\epsilon)\)。
[构造程序](../src/v20endface_psbuild.py)分别给出 191 和 322 个展开项。

## 3　逐层积分与边界

[微分系统](../src/v20endface_pssys.py)以相邻关系将两个 Gauss 函数降至 \((F,\theta F/\epsilon)\)，\(\theta=z\partial_z\)。角函数种子取 \(F={}_2F_1(-3\epsilon,-\epsilon;1-5\epsilon;1-1/L_m)\)，同时乘 \(L_m^{3\epsilon}\)。能量种子取 \({}_2F_1(2\epsilon,-6\epsilon;1-6\epsilon;1-D)\)。在 \(J\) 中的三个根为 \(0,p_0,p_1\)，后二者满足 \(L_m=0,1\)。各根的留数矩阵除以 \(\epsilon\) 后为
\[
 -I,\qquad \begin{pmatrix}3&-1\\3&-1\end{pmatrix},\qquad
 \begin{pmatrix}0&1\\0&5\end{pmatrix}.
\]
把 \(J\) 的三个对数矩乘 \(\epsilon\) 后与上端点的取值一并传给 \(n\)。分部积分时必须保留 \(J=1\) 的边界。所有根差以及根到两端点的距离分解到 \(D,1-D,n,1-n,B,n+(1-n)D\)。再处理 \(n\) 的四个对数矩，最后 \(D\) 的系统为 64 维，只剩根 \(0,1,-1\)。[有理降阶](../src/v20endface_psreduce.py)按 \(\epsilon\) 精确算到所需阶数。

在 \(D\to1\) 取切向边界。GS 有 \(L_g\to1\)，三个 \(J\) 对数矩与上端点的标量边界依次为 \((-1,0,0,1)\)，对应的角函数第二分量均为零。PS 有 \(L_q\to1+nJ/(1-n)\)，在 \(n=0\) 取 \((-1,0,-1,1)\)。第三项还需加
\[
 (1-D)^{-\epsilon}(1-n)^{-\epsilon}\Gamma(1-\epsilon)\Gamma(1+\epsilon)
\]
对应的边界分支。它来自 \(p_1\) 和 0 合并时，在 \(J\) 约为 \((1-D)(1-n)\) 的区域积 \(\epsilon J^{-\epsilon}/(J-p_1)\)。随后先沿 \(n\) 作 \(0,1\) 两字母传输，再由 \(D=1\) 走至 0。[解析程序](../src/v20endface_psexact.py)在此步将交错 Euler 和化到权五，最终结果中非普通 zeta 常数全部消去。

\(D=0\) 的留数矩阵有半单零本征值。引入 \(D^{\eta\epsilon}\)，取非零本征空间的逆及零空间投影，并保留有理降阶系数的一次 \(\eta\) 导数。\(k>0\) 组的 \(\eta^{-1}\) 项逐色消掉。\(k=0\) 组的 \(1/\Gamma(k)\) 会与同阶径向极点相消，仅 GS 有贡献。其来源是 \(u,v\to1\) 时的共同径向缩放，此时 \(D\) 正比于 \(1-v\)。计算上用 \(\eta\epsilon\) 乘该组的 \(\eta^{-1}\) 系数。独立处理时直接以 \(V\) 作径向尺度，积掉自由的初级胶子横向动量，得到
\[
 \frac{\Gamma(H-1)\Gamma(H+d)\Gamma(1-d-H)}
 {\Gamma(-d)\Gamma(2H+d-1)}
\]
乘位移模平方的 \(2\epsilon\) 次幂。剩下只含 \(n\) 上的单个 Gauss 函数。[独立代码](../src/v20endface_radial.py)的五个系数与该投影[最大绝对差](../results/v20endface_radial.json)为 \(6.31\times10^{-35}\)。

另用[双端幂级数](../src/v20endface_pscheck.py)替代 \(D\) 的整个交错 Euler 和传输，在右半区展开方程的基本解，在左半区展开伴随方程的原函数。[数值记录](../results/v20endface_pscheck.json)中相对 \(1+|\text{解析值}|\) 的最大差为 \(4.17\times10^{-12}\)。此检查共享降阶和 \(n\) 的边界。上述数值差异均不作严格误差界。
