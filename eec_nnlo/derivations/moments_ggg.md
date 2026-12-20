# 纯三胶子切割的自关联与包容率

以下只指 [amplitude_ggg.md](amplitude_ggg.md) 中的 $ggg$ 切割，剥去 $a^3\kappa$，
$\kappa=(\sum_f e_f)^2d^{abc}d^{abc}/(N_c\sum_f e_f^2)$。该切割在四维有限。逐事例对自关联权 $\sum_i x_i^2/4$ 做解析积分，得到
$$
\boxed{V_{0,3}^{ggg}/\kappa=-\frac{1066661}{124416}
 -\frac{25\zeta_3}{18}-\frac{7\pi^2\zeta_3}{96}
 +\frac{167\zeta_5}{96}+\frac{427\pi^4}{11520}
 +\frac{12215\pi^2}{20736}
 =0.120357151878168867403868228467\ldots .}
$$
这是该有限末态的接触项。矢量 singlet 的其他切割还要分别处理。这里无需从两个全区间守恒关系反演。

## 1. 固定一条边的解析积分

$x,y,w=1-x-y$ 是三个两体不变量，均以 $Q^2$ 归一。对称多项式权 $O(x,y,w)$ 下，循环置换等价，故
$$
 \frac1{48}\int dx\,dy\,H(x,y,w)O
 =\frac18\int_0^1 dv\int_0^vdy\,[2/3+S(1-v,y,v-y)]O,\qquad v=1-x .
$$
$H$ 和 $S$ 是 src/amplitude_ggg.py 的 H 和 single。复用 src/amplitude_reduce.py 生成的 results/amplitude_rational.json。$S$ 为有理函数乘 $L^l\ln^i y\,D^j$ 的和，其中
$$
 L=\ln(1-v),\quad D=\operatorname{Li}_2(v)-\operatorname{Li}_2(y)+\ln y[L-\ln(1-y)].
$$
有 $D(v,v)=0$，
$$
 \partial_y D=L/y+\ln y/(1-y),\qquad
 \partial_v D=-L/v-\ln y/(1-v).
$$
对固定 $v$ 部分分式，多项式和高次极点按 $\int R g=[P g]-\int P g'$ 降权，$P'=R$。分项边界在 $y=0,v$ 分别取幂与对数展开的常数。零点无 $1/y^m$ 的高次极点，故此处只用 $D$ 的无对数部分 $\operatorname{Li}_2(v)$。上端用 $\partial_y D$ 的级数和 $D(v,v)=0$ 生成所有 Taylor 系数，程序中的 top 实现了该递推。

## 2. 三组主积分和边界

记 $g_{ij}=\ln^i y\,D^j$。三个剩余核 $b=0,1,v$ 分别为 $1/y,1/(1-y),1/(v-y)$，相应积分记 $J_b(i,j)$，仍取上述有限部。设 $G_{b\mathbf w}(v)=\int_0^vdt\,G_{\mathbf w}(t)/(t-b)$。当 $j=0$ 时
$$
\begin{aligned}
 J_0(i,0)&=\ln^{i+1}v/(i+1),\quad
 J_1(i,0)=-i!G_{1,0^i}(v),\\
 J_v(i,0)&=\ln^{i+1}v+\sum_{h=1}^i\binom ih(-1)^h h!\zeta_{h+1}\ln^{i-h}v .
\end{aligned}
$$
最后一式取 $y=vt$ 后把对数展开，其中 $\ln^{i+1}v$ 来自 $v-y$ 的截断尺度。$j>0$ 时，$g_{ij}$ 在上限消失，且各 $J_b$ 在 $v\to0$ 为幂抑制乘对数，有
$$
\begin{aligned}
 \partial_v J_b(i,j)
 &=-\frac{j L}v J_b(i,j-1)-\frac{j}{1-v}J_b(i+1,j-1)\qquad (b=0,1),\\
 \partial_v J_v(i,j)&=\frac iv J_v(i-1,j)
 -\frac{j}{v(1-v)}J_1(i+1,j-1).
\end{aligned}
$$
第二行因 $y=vt$ 时 $dD/dv=(y-v)\ln y/[v(1-v)(1-y)]$。递推至 $j=0$ 后用 shuffle 乘法，前置对应字母即可逐项积分。两个权分别为 $1$ 和 $[(x+y)^2+(1-x)^2+(1-y)^2]/4$。所得一维积分都含 27 个 GPL 字系数，保存在 data/moments_ggg_inclusive.json 与 data/moments_ggg_self_contact.json。

最后的有理系数只有 0、1 两处极点。简单极点直接前置字母。其余用 src/moments_v0.py 的单项式矩递推和路径拼接
$$
 G_{a_1\ldots a_n}(1-u)=\sum_{j=0}^n G_{1-a_1,\ldots,1-a_j}(u)
 \operatorname{Reg}G_{a_{j+1},\ldots,a_n}(1).
$$
得到上面的自关联结果，以及
$$
 I_{ggg}/\kappa=-31/12+41\pi^2/144-8\zeta_3/3+7\pi^4/720-\pi^2\zeta_3/6+25\zeta_5/6 .
$$
后一式与 [JMS 2211.08446v2](https://arxiv.org/abs/2211.08446v2) 第 3.2 节 (3.60–61) 逐项相同。与 results/amplitude_dalitz.json 中在独立分区的 50 阶数值积分比较，自关联与包容率绝对差为 $3.17\times10^{-18}$、$8.00\times10^{-18}$。这些数值未参与解析求解。命令为 python src/amplitude_reduce.py，python src/moments_ggg.py 和 python tests/test_moments.py。最后两步读取已有 results/amplitude_dalitz.json 作比较。机器结果见 results/moments_ggg.json。

## 3. 额外的双端消失权重

再把权改成 $z(1-z)$，在三体事例上有
$$
 O=\frac12\sum_{i<j}s_{ij}(1-z_{ij})
 =\frac{xyw}{(1-x)(1-y)(1-w)}.
$$
相对上一节只多出一个极点 $1/(x+y)$。记
$$
 J_m(i,j)=\int_0^v\frac{g_{ij}}{1-v+y}\,dy .
$$
该积分在 $v=0$ 消失。因 $\partial_v(1-v+y)^{-1}=-\partial_y(1-v+y)^{-1}$，分部积分并保留 $y=0$ 的有限部分得
$$
\begin{aligned}
 \partial_v J_m(i,j)
 &=\frac{\delta_{i0}\operatorname{Li}_2(v)^j}{1-v}
 +\frac{i}{1-v}(J_0-J_m)(i-1,j)\\
 &\quad+\frac{jL}{1-v}(J_0-J_m)(i,j-1)-\frac{jL}{v}J_m(i,j-1)\\
 &\quad+\frac{j}{2-v}(J_1+J_m)(i+1,j-1)-\frac{j}{1-v}J_m(i+1,j-1).
\end{aligned}
$$
由此得到 69 个 GPL 字的一维积分，字母 $0,1,2$。结果在 data/moments_ggg_z1mz.json。对 $I_{b,n}(w)=\int_0^1 dv\,G_w(v)/(v-b)^n$，$n=1$ 时为 $\operatorname{Reg}G_{b,w}(1)$。若 $n\ne1$，以 $(v-b)^{1-n}/(1-n)$ 分部积分，边界按上节取展开的常数项，余项含 $G_w'$，字长降低一阶。多项式用 $b=0,n\le0$ 表示。将首字母为 1 或末字母为 0 的常数按 shuffle 约化，普通 MZV 到权 5 用有理系数与 zeta 值表示。完整解析式存于 results/moments_ggg_z1mz.json 的 exact 字段，记号 G0121 即 $G_{0,1,2,1}(1)$，同理定义其余共 163 个 GPL 常数。这里未断言该表示线性无关或权 6 常数不能继续化简。

数值求值按路径在 $1/2$ 拼接。设 $w=(a_1,\ldots,a_n)$，则
$$
 \operatorname{Reg}G_w(1)=\sum_{j=0}^n(-1)^j
 G_{1-a_j,\ldots,1-a_1}(1/2)\,G_{a_{j+1},\ldots,a_n}(1/2).
$$
每一段的非零字母模至少为 1，可对 $G_w(t)=\sum_{m,k}c_{m,k}t^m\ln^k t$ 由导数递推。$m=0$ 时只需空字和全零字，$m>0$ 用 $m c_{m,k}+(k+1)c_{m,k+1}=[t^{m-1}\ln^k t]\,G_{w'}(t)/(t-a_1)$，$w'$ 去掉首字母。复算运行 python src/moments_ggg_weight.py，得到
$$
 \int_0^1 dz\,z(1-z)\,C_{ggg}(z)/\kappa
 =0.01597562922494588659291198968094510\ldots .
$$
这与 50 阶独立二维积分的绝对差约 $2.05\times10^{-30}$，只指已存储数字之间的差。换成 C 参数一阶矩再乘 6。
