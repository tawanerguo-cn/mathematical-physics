# 同味交换单泡全角积分的有理化与字母表

这里进一步处理 [exch.md](exch.md) 第 3、4 节的四体角积分。对一般 \(0<z<1\)，给出将两根号分支分别约化为有理线性极点的换元、端点处理和剩余变量次序。结论是该子项可在至多权重四的 GPL 中表达。终层字母允许代数地依赖 \(z\)。本页已实现前两角积分与字母投影，尚未生成最外两层的全部 GPL 系数。全角数值实现仍可使用 [exch.py](../src/exch.py)。

## 1. 外层换元

对任一被测对，用 \(x=x_i,y=x_j,g=zxy,A=x-g,B=y-g,m=1+g-x-y\)。取
\[
 q=\frac{1-p}{1-zp},\quad r=p+q-1=zpq,\quad
 a=1-p,\quad b=1-q,\quad c=1-r,\quad k=a/b,
\]
\[
 x=sp,\quad y=sq,\qquad
 \rho=\frac{1-s}{1-rs},\quad s=\frac{1-\rho}{1-r\rho},\qquad 0<p,\rho<1.
\]
这里 \(q\) 是无量纲参数。对每条从原点出发的固定 \(x/y\) 射线，\((p,q)\) 为它在 \(m=0\) 上的交点，故覆盖物理区且内部唯一。直接算得
\[
 m=(1-s)(1-rs),\quad
 (A+B)^2-4gm=s^2 c^2,\qquad
 \frac{(xy)^2}2 dx\,dy=
 \frac{s^5 p^2 q^2 c^2}{2(1-zp)(1-r\rho)^2}dp\,d\rho .
\]
这一步有理化了潜在的反冲速度根号。\(g=rs^2,A=s(p-rs),B=s(q-rs)\)。以下用 \(t\) 代表原来的极角变量 \(\lambda\)。

## 2. 在有理化前处理三次根号分母

按 [exch_reduce.py](../src/exch_reduce.py) 的 fields 分解，对 \(\Delta_-\) 分支先反射 \(t\to1-t\)。其余带根的积分均可写成
\[
 \int_0^1 dt\, L(t)\left[\frac{V_1(t)}{D}+\frac{V_3(t)}{D^3}\right],
 \quad D=\sqrt{P(t)},\qquad P(t)=d_0^2+2d_1t+d_2 t^2,
\]
\[
 Z=\frac{gm}{AB},\quad d_0=g+BZ,\quad
 d_1=d_0[A+B(1-2Z)]-2B^2 Z(1-Z),\qquad d_2=s^2c^2.
\]
这里 \(L=1\) 或测量行规定的对数。\(V_1\) 可能有 \(t,1-t,g+At\) 三种分母，\(V_3\) 可选成一次以下多项式。具体地，把 \(V_1+V_3/P\) 乘 \(P\) 后记为 \(N/M\)，取 \(V_3=N M^{-1}\bmod P\)。逆元只产生已知因子。除了 \(P(0),P(1)\)，还可出现 \(P(-g/A)=g^2(B+m)^2/A^2\)。

各分支分别减去 \(\alpha/t+\beta/(1-t)\) 的端点系数，再加总。对反射过的分支，在原坐标检验时交换这两个系数。它们在每行总和为零， sign 分支须计入两端不同的符号。以下展示去除 \(D^{-3}\) 的步骤。令
\[
 \mathcal D=d_2d_0^2-d_1^2=\frac{4s^4r^2abm}{(p-rs)^2}>0,
 \quad K=\frac{d_2 t+d_1}{\mathcal D},\quad
 J=\frac{V_3 K}{D},\quad J_*=J(0)(1-t)+tJ(1).
\]
由 \((K/D)'=1/D^3\)，有
\[
 \begin{aligned}
 \int_0^1 L\left(\frac{V_1}D+\frac{V_3}{D^3}
     -\frac\alpha t-\frac\beta{1-t}\right)dt
 =&\int_0^1 L\left[\frac{V_1-V_3'K}D+J(1)-J(0)
      -\frac\alpha t-\frac\beta{1-t}\right]dt\\
 &-\int_0^1 L'(J-J_*)\,dt .
 \end{aligned}
\]
这个写法中，即使 \(L\) 自身在端点有对数，边界项也严格为零。尤其需用 \(V_3'K\)，对整个 \(V_3K\) 求导会重复计入 \(K'\)。分部积分后，\(D\) 仅出现在 \(dt/D\) 中。

## 3. 极角字母

换元
\[
 t=\frac{r(h-1)(b h+a\rho)}{c(b+ra\rho)h},\qquad 1<h<1/r .
\]
有
\[
 1-t=\frac{(1-rh)(b h+ra\rho)}{c(b+ra\rho)h},\qquad
 g+At=\frac{sr(a+b h)(h-\rho)}{c(1-r\rho)h},
\]
\[
 D=\frac{sr(b h^2+a\rho)}{(b+ra\rho)h},\qquad
 \frac{dt}D=\frac{dh}{s c h}.
\]
\(D\) 的分子含二次项，已由前一步消去作分母的可能。\(D>0\) 也保证换元沿实轴单调。没有根号的部分，以及 \(\operatorname{sgn}(t-Z)\) 的部分，可以保留 \(t\) 直接积分。后者的分段点
\[
 Z=\frac{r\rho c^2}{(b+ra\rho)(a+rb\rho)},\qquad
 1-Z=\frac{ab(1-r\rho)^2}{(b+ra\rho)(a+rb\rho)}
\]
只引入已有因子，因为 \(Z+g/A=g(B+m)/(AB)\)。变换后根号分支中 \(h\) 的所有极点和对数零点都在
\[
 \mathcal A_h=\{0,1,1/r,-k\rho,-rk\rho,-k,\rho\}.
\]
内部无极点。计算程序线性映射回 \([0,1]\) 并做精确部分分式，只需实线性分母。

## 4. 后两层的线性可约性

对含移动字母的 GPL 取全微分，每个微分形式都是两字母差或字母与端点之差的 \(d\ln\)。部分分式和高阶极点分部积分也只会用到首项系数和根的差。因此可递归地把这些因子投影到下一变量。需要一并考虑外层测量和 \(J(0),J(1)\) 等前因子。除了上述表，还需要
\[
 1\!\pm\! r,\quad p-rs,\quad q-rs,\quad 1-ps,\quad1-qs,
 \quad D(0)=\frac{sr(b+a\rho)}{b+ra\rho},\quad
 D(1)=\frac{s(b+r^2a\rho)}{b+ra\rho}.
\]
例如 \(p-rs=(b+ra\rho)/(1-r\rho)\)。[exch_alphabet.py](../src/exch_alphabet.py) 对这些因子及 \(\mathcal A_h\) 两两差分解，得到足够的下一层字母
\[
 \mathcal A_\rho=\{0,1,1/r,-k,-1/k,-1/(rk),-k/r,-1/(r^2 k)\}.
\]
在 \(0<\rho<1\) 也无内部极点。继续投影并代入 \(q=(1-p)/(1-zp)\)，得到末层因子
\[
 \begin{aligned}
 &p,\quad p-1,\quad pz-1,\quad zp^2-1,\quad zp^2-2p+1,\quad zp^2-2zp+1,\\
 &zp^2-2zp+2z-1,\quad zp^2-zp+z-1,\quad
 zp^2-zp-p+z,\quad z^2p^2-zp-p+1 .
 \end{aligned}
\]
对固定 \(z\) 只须在代数扩域内分裂这些至多二次的 \(p\) 多项式。上述为足够字母，并未断言最小性。原有一重对数，三个依次线性可约的变量 \(h,\rho,p\) 各至多增加一个权重。因而这一参数积分可在至多权重四的 GPL 代数中处理。

末层有些根会落在 \(0<p<1\)。例如 \(zp^2-2p+1=0\) 时两个负的 \(\rho\) 极点重合。出现这种情形应在未拆开退化的分母上取连续极限，或让 \(p\) 积分路径一致地绕开这些投影点后再合并。它们在原始正区积分里没有相应的内部极点。若要逐字母计算完整表达式，还要随路径固定端点常数和有限部。当前交付未将这两个外层积分制成求值用 GPL 表。

## 5. 已执行的检验

[exch_linear.py](../src/exch_linear.py) 对每个测试点逐行计算 \(D^{-3}\) 分部积分、端点抵消、有理化、实线性部分分式及解析对数积分。使用 \(42\) 位工作精度，将结果与原极角上分段积分作比较，四行各取无对数和对数两列。

|\((z,p,\rho)\)|八项最大绝对差|
|---|---|
|\((1/2,1/3,2/5)\)|\(1.07\times10^{-40}\) 以内|
|\((3/4,4/7,3/5)\)|\(6.89\times10^{-41}\) 以内|
|\((1/10,2/3,5/8)\)|\(2.39\times10^{-39}\) 以内|

[字母投影结果](../results/exch_alphabet.json) 与 [角积分数据](../results/exch_linear.json) 均可在项目根目录复现。

```bash
python src/exch_alphabet.py
python src/exch_linear.py
python tests/test_exch.py -v
```
