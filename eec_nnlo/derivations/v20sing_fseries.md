# 完整四夸克有限余项 F 的分区矩

[六个局域探测对的通用 Poisson 投影](v20sing_fphi.md) 可以精确消去一个方位角。这里给出另一种对整个切口求值的级数，把两组测量的共线点全部移到边界，可直接代入单态总式。本页的 \(F\) 只含 [有限余项](singlet_rv.md)，软匹配项 \(G_P\) 另算。

## 一、将四个共线点移至边界

沿用[局域反冲](v20sing.md)的 \(A,B\) 两条测量腿，\(C,D\) 为未测背向的两条腿。以
\[
 a=\sqrt P,\qquad H=1-a^2,\qquad d=\sqrt{1-z+za^2},
 \qquad r=\frac{w}{d(1-w)}
\]
参数化能量，\(0<a,w<1\)。这里用 \(d\) 表示原页中 \(d\) 的正平方根。记
\[
 U=\frac{Hdw}{1-w+dw},\quad V=\frac{Hd(1-w)}{d(1-w)+w},\quad
 c=\frac{\sqrt{1-z}}d,\quad s=\frac{a\sqrt z}d,\quad
 N^2=(1+t^2)(1+k^2).
\]
在反冲静系选正向旋量
\[
 A=\sqrt{U/a}(1,0),\quad B=\sqrt{V/a}(c,s),\quad
 C=\frac{\sqrt{a}}N(1-itk,t+ik),\quad
 D=\frac{\sqrt{a}}N(-t+ik,1+itk).
\]
\(C\) 的经度和纬度为 \(2\arctan t,2\arctan k\)，经度原点为 \(A\)，\(B\) 的经度为 \(\beta=2\arctan(s/c)\)。以 \(F_*(A,B,C,D)\) 记 singlet_rv.sym 的 F 分量，已包括有序核八排列和除以 64。取
\[
 {\cal K}_s=2F_*(A,B,C,D),\qquad
 {\cal K}_c=2F_*(A,C,B,D)+2F_*(A,D,B,C).
\]
第二式在积分下给异线探测对的四倍。两个核各自在交换 \(A,B\) 及交换 \(C,D\) 下不变。交换测量腿时一并换元 \(w\leftrightarrow1-w\)。利用这些变换和镜面反射，整球可折叠到 \(C\) 最靠近 \(A\)、纬度为正的区域，重数 8。该区域在四个方向 \(A,B,-A,-B\) 的经度中点之间，
\[
 -( \pi-\beta)/2 <2\arctan t<\beta/2,\qquad
 -T_-<t<T_+,\quad 0<k<1,\qquad
 T_-=\frac c{1+s},\qquad T_+=\frac s{1+c}.
\]
折叠后的含测量相空间是
\[
 \frac{aH^5[w(1-w)]^2}{[(1-w+dw)(d(1-w)+w)]^3}
 \frac8\pi\frac{1-k^2}{(1+t^2)(1+k^2)^2}\,da\,dw\,dt\,dk . \tag{1}
\]
正负两半各以 \(T=T_\pm\) 分成三图，取 \(0<u,v<1\)。

| \(|t|\) | \(k\) | 雅可比 |
|---:|---:|---:|
| \(Tu\) | \(Tuv\) | \(T^2u\) |
| \(Tuv\) | \(Tu\) | \(T^2u\) |
| \(Tv\) | \(T+(1-T)u\) | \(T(1-T)\) |

这六张图把 \(C=A\) 的小距离同 \(T_+\to0\) 的极限同时解开。令 \(a=\alpha^2,\ u=\xi^2\)。把 (1)、表中雅可比和 \(4\alpha\xi\) 乘入 \({\cal K}_s,{\cal K}_c\)，六图相加得到两个单位立方密度 \(f(\alpha,w,\xi,v)\)。

## 二、矩的定义和收敛

对 \(m\) 个内点 \(\theta_j=(j+1/2)\pi/m,\ x_j=(1-\cos\theta_j)/2\) 取余弦插值。每个模的原函数值来自
\(\int_0^1 T_{2k}(1-2x)\,dx=1/(1-4k^2)\)，奇模为零。因此每个轴的权为
\[
 W_{m,j}=\frac1m\left(1-2\sum_{k=1}^{\lfloor m/2\rfloor}
 \frac{\cos(2k\theta_j)}{4k^2-1}\right).
\]
令 \(M(n)\) 是四轴权的直积作用在 \(f\) 上，记
\[
 b=4+4l,\quad n(l)=(b,b,2\lceil3b/8\rceil,2\lceil5b/16\rceil),\quad
 C_l=M(n(l)),\quad l_j=2^{j+1}-1.
\]
同线和异线各自的精确结果是
\[
 \boxed{\,C_1+\sum_{j\ge0}(C_{l_{j+1}}-C_{l_j})\,} . \tag{2}
\]
所有余弦节点均为代数数。有限项只用代数运算、对数、二对数和 \(\pi\)。这是经过奇面分区的 Fejér 矩级数，取一个有限阶仍需在四维求值。它没有将 F 化成固定长度的 GPL。

收敛论证与[盒图矩级数第三节](v20sing_box.md)共用[四体重叠面分析](srv3_fan.md)给出的**合并振幅**解析性和幂余量。此处四个随角度变化的质量为
\[
 \frac1{N^2}\left(
 U(t^2+k^2),\ U(1+t^2 k^2),\
 V[(ct-s)^2+k^2(c+st)^2],\
 V[(c+st)^2+k^2(ct-s)^2]\right).
\]
当 \(t\ge0\) 时 \(s-ct\ge s/(1+c)\)，当 \(t\le0\) 时 \(c+st\ge c/(1+s)\)。其余有符号差各自是非负和。在任一开角紧集，\(1-T_+\) 有正下界，\(1-T_-=(1+s-c)/(1+s)\) 使用 \(1-c=s^2/(1+c)\)。所以六图内每个不变质量和雅可比在相对复扰动下均有界地相对变化。令 \(\delta_i=\min(x_i,1-x_i)\)，\(D_i=x_i(1-x_i)\partial_i\)。与盒图相同的角落幂代换、Gram 零点联合解析延拓和紧性论证给出
\[
 \int \prod_{i=1}^4\delta_i^{-\eta}
       \left| D_1^{k_1}\cdots D_4^{k_4} f\right|\,d^4x <\infty,\qquad
 0\le k_i\le 2,
\]
其中 \(\eta>0\) 可以依赖开角紧集。这里不对奇点附近的单个标量系数各取绝对值。

每轴距端点 \(h\) 的二倍区间上，节点总权为 \(O(h)\)。在四轴区间内反复用微积分基本定理，边带 \(\min\delta_i<\epsilon\) 的矩尾部与连续积分尾部均为 \(O(\epsilon^\eta)\)。切去边带后的密度的一阶导数至多 \(O(\epsilon^{-5})\)，用 Bernstein 多项式逼近和矩的低次精确性得到内部误差 \(O(b^{-1/2}\epsilon^{-5})\)。取 \(\epsilon=b^{-1/12}\) 可知 (2) 的二倍级差绝对可和。此处没有求出这些上界的常数，不能据此认证第三级小数。

## 三、交叉检查与复算

[生成器](../src/v20sing_fkernel.py) 从已固定的 singlet_rv.py 读出有序振幅。[数值核](../src/v20sing_fkernel.cpp) 使用局域 \(4321\) 反演对称性将八项并成四项，使用 \(Q=R_0 R_0^\dagger\) 的三角分解把正向旋量变到 \(q\) 静系，再作三组电流投影。[独立验证](../tests/v20sing_fkernel_check.py) 从四矢量显式 boost 后运行原六方向 Python 核，16 个内部事件上四个分量的最大缩放差为 [\(1.90\times10^{-14}\)](../results/v20sing_fkernel.json)。

| \(z\) | \(F_s\) | \(F_c\) | \(F_s+F_c\) | 同阶 Legendre 总和 |
|---:|---:|---:|---:|---:|
| [0.37](../results/v20sing_fseries_37_100.json) | 0.0304153864 | 0.0852430538 | 0.1156584402 | 0.1156578968 |
| [0.5](../results/v20sing_fseries_1_2.json) | 0.0392246028 | 0.1055007552 | 0.1447253580 | 0.1447247733 |
| [0.75](../results/v20sing_fseries_3_4.json) | 0.0822604427 | 0.1905427070 | 0.2728031497 | 0.2728019828 |

前三列取 \(n=(16,16,12,10)\)。直接将核换成 1 时，应得 \({}_2F_1(3,3;7;z)/360\)，这三个角的相空间矩与该式的绝对差均小于 \(8.8\times10^{-10}\)。Legendre 采用同一分区和相同核，仅独立改变矩。两种有限值的差并非严格的余项界。

    python src/v20sing_fkernel.py double
    python src/v20sing_fkernel.py long
    python tests/v20sing_fkernel_check.py
    python src/v20sing_fseries.py .5 .37 .75

[接口](../src/v20sing_fseries.py) 的 evaluate(z, level_orders(l)) 返回含重数的 same、cross、total 及相空间检验。微小的 Gram 行列式和极端端点需要额外保护位，单一固定浮点精度没有覆盖整个开区间的误差保证。
