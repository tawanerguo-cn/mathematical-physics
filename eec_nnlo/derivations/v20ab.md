# 初级线全部五体探测对的解析角积分

计算 \(C_F^2 T_Fn_f\) 时，最难做数值积分的量是次级对虚度 \(u\) 趋零时初级线实发射留下的有限差 \(R\)。这里对任意 \(0<z<1,\ 0<u<1\) 先积掉五体中所有未测方向。极点和相空间 Jacobian 一并保留。结果为显式实对数和代数函数组成的低维积分。最后的质量积分及其数值精度另列。

## 约定和匹配

采用[本项目约定](conventions.md)，无质量电磁矢量流，CDR，\(a=\alpha_s(Q)/(2\pi)\)，Born 归一。下文已提出 \(a^3 C_F^2 T_F n_f\)。\(z=(1-\cos\chi)/2\)，从每单位余弦到每单位 z 乘 2。每无序异腿对权 \(x_i x_j/2\)。采用 \(\alpha_s/(4\pi)\) 的三阶系数应乘 8，总截面归一需改为 \(C-r_1 B+(r_1^2-r_2)A\)，背对背变量为 \(1-z\)。

令 \(K=p_3+p_4,\ u=K^2,\ Q^2=1,\ g=p_5,\ P=Q-K,\ S=P^2\)。这里的初级系统含 \(q_1,\bar q_2,g\)。PP 是其中两个探测器，PS 是其中任一条与次级腿，SS 同击次级对。只计算[初级平方](abrr.md)的 \(|P_{\rm amp}|^2\)，四维张量用 21 对迹的原表。按[谱匹配](primary_match.md)使用
\[
 C_{FFf}=V-2X+P_{SS}+P_{\rm fin}+D_3-\frac{10}{9}F_0+R,\qquad
 R=\int_0^1\frac{du}{u}\left[u(D_{\rm PP}+D_{\rm PS})-\frac23\{\mathcal M(u)+F_0\}\right].
\]
\(D_i\) 只指五体实发射减同一初级天线，尚未加 \(3\mathcal B/2\) 或有限干涉。\(P_{SS}\) 的五体部分是 \(\int_0^1du\,D_{\rm SS}\)。[单未分辨推导](primary_sub.md)先在 d 维将积分天线与形状因子合并，剩下的差在固定正 u 下可以取四维。下文的解析调节作用于这对差，不替代原有的 CDR 重整化。

## 1 统一的未测球面积分

两体反冲系统的一个方向记为单位向量 \(\boldsymbol n\)，球面归一。传播子是 \(L=A+\boldsymbol l\cdot\boldsymbol n\) 这样的仿射形式，所有 \(\boldsymbol l\) 在一个平面内。取平面上的两个坐标 \(t,v\)。迹的分子是关于它们的多项式。真正的共线极点是 \(t=0,1\) 或 v 的端点，单个这样的分母同一方向至多出现一次。代码在原整数迹上逐项消去 \(s_{15},s_{25}\) 的伪双极。

[球面程序](../src/v20ab_sphere.py)用以下递推完成积分。

1. 若两条平行线的常数项不同，取其线性组合为 1 消去一条。三方向并存时同理。下文的三线关系只会出现非零常数。在 PS 的胶子类，例如 \((p_i+K+g)^2-(p_i+K)^2-s_{ig}=2g\cdot K>0\)，交换两条未测腿后也成立。PP 的 PG 排序用 \(D_4-D_3+s_{25}=1-rm-u-A>0\)。
2. 有两个独立方向时，把分子中的 t 或 v 表成两条分母和常数的线性组合。只有一条 \(L\) 时，在固定 \(L\) 的圆上先作横向矩，再积 \(L\) 的实幂。无分母时球面偶矩为所有配对除以 \((2j+1)!!\)。
3. 对 \(M=B+\boldsymbol m\cdot\boldsymbol n\)，令 \(d=A^2-\boldsymbol l^2,\ e=B^2-\boldsymbol m^2,\ c=AB-\boldsymbol l\cdot\boldsymbol m,\ \Delta=c^2-de\)。对正的两条分母有
\[
 \left\langle\frac1{LM}\right\rangle
 =\int_0^\infty\frac{ds}{d+2cs+es^2}
 =\frac{\ln[(c+\sqrt\Delta)^2/(de)]}{2\sqrt\Delta}.
\]
第一步是 Feynman 参数与 \(\langle L^{-2}\rangle=1/d\)。重数二以固定方向的 \(-\partial_A,-\partial_B\) 生成。\(\Delta/c^2\) 很小时用 \(\operatorname{atanh}\sqrt s/\sqrt s\) 的零点级数及其导数。
4. 若 \(L=2At\)，取 \(t>\epsilon\) 后的常数项，记为 FP。换成 \(L+2A\epsilon\) 的单极正则化给同一常数。于是 \(\operatorname{FP}\langle L^{-1}\rangle=0\)，且
\[
 \operatorname{FP}\left\langle\frac1{LM}\right\rangle
 =\frac{\ln[(c/A)^2/e]}{2c}.
\]
两条不同的光状方向都以自己的单位角变量去极点时，FP 为 \(\ln[c/(2AB)]/c\)。这两个局部端点不相交，可分别取极限。所有根取正，所有带实参数的对数均取实支。

## 2 混合测量和 SS

在 \(P\) 静系取一根标定方向，写 \(P=a+b,\ a^2=b^2=0\)。定义 \(A=2a\cdot K,\ B=2b\cdot K,\ D=AB-uS\)。被测初级腿 \(m=(1-\lambda)a\)，另两条未测腿
\[
 c=\lambda(1-t)a+tb+d_\perp,\qquad r=P-m-c,\qquad
 d_\perp^2=-S\lambda t(1-t),\quad
 v=2c\cdot K=\lambda A(1-t)+Bt+w .
\]
\(d_\perp\) 垂直于 a,b，\(w=2\sqrt{\lambda D t(1-t)}\cos\phi\)。球面测度为 \(dt\,d\phi/(2\pi)\)，于是
\[
 \langle t\rangle=\tfrac12,\quad\langle v\rangle=(B+\lambda A)/2,\quad
 \boldsymbol t^2=\tfrac14,\quad
 \boldsymbol t\cdot\boldsymbol v=(B-\lambda A)/4,\quad
 \boldsymbol v^2=(B+\lambda A)^2/4-uS\lambda .
\]
定义 \(N=(p_3-p_4)/\sqrt u\)。对固定次级方向保留 \(N_a=N\cdot a,N_b=N\cdot b\) 与 N 在垂直于 a,b,K 的空间方向分量 \(N_\perp\)。反射平均中
\[
 N\cdot d_\perp=
 \frac{w(BN_a+AN_b)}{2D}
 \ \pm\sqrt{S\left[\lambda t(1-t)-w^2/(4D)\right]}N_\perp .
\]
因此无需先平均次级自旋。结果保留 \(1,N_a^2,N_a N_b,N_b^2,S N_\perp^2\) 的五个系数。表观 \(D^{-1}\) 在坐标退化处需用连续极限。

令 \(H_q\) 为 \((p_1,p_2,g)=(m,r,c),\ \lambda=x\) 时 \(u|P_{\rm amp}|^2/2\) 的球面 FP。令 \(H_g\) 为 \((c,r,m),\ \lambda=1-x\) 时同一量。六个传播子只沿 \(t,v,v+(1-\lambda)S t\) 三个方向。[系数程序](../src/v20ab_kernel.py)先作球面积分。记 \(B_*=u\mathcal B(a,b,p_3,p_4)/2\)，
\[
 a_x=\frac{-2(1-x)+(1-x)^2/2}{x}.
\]
此式来自 \(\operatorname{FP}\int_0^1(1-x)\mathcal A(x,(1-x)t)\,dt\)。有效张量为
\[
 \begin{aligned}
 T_{\rm PS}&=\int_0^1dx
 \left[\frac{S(1-x)^2}{2}H_q+\frac{S x^2}{4}H_g
 -(a_x+1/2)B_*\right],\\
 T_{\rm SS}&=\int_0^1dx
 \left[\frac{S(1-x)}2H_q-a_xB_*\right].
 \end{aligned}
\]
PS 式中初级夸克代表需乘 2，胶子贡献已在括号中除以 2。SS 式仅借夸克作标定轴，不再乘 2。两式均替代原测量中的四体树，替换为 \(2T/u\) 后沿用原 \(1/16\) 及反冲相空间。次级方向对 PS 用[圆周张量](primary_fixed.md)精确积分，SS 用[方位均值](primary_ss.md)。故 PS 每个正 u 剩三个实变量，SS 连正 u 一起只剩四个。

### 共线换元的有限项

先用共同截断 \(s_{15}/S,s_{25}/S>\epsilon\) 推导。初级方向取均匀平均后，每条测量可单独把标定轴旋转至相应方向。夸克项在 \(x=s_{25}/S\) 固定时，\(s_{15}/S=(1-x)t\)，相空间 Jacobian 为 \(1-x\)，能量再带 \(1-x\)。胶子项在 \(x=(s_{15}+s_{25})/S\) 固定时，\(s_{15}/S=xt\)，相空间与能量各带 x。

在夸克项减天线后，\(t=0\) 的留数为 \(-[1+(1-x)^2]B_*\)。胶子项在 0 和 1 两端的留数各为其相反数的一半。物理截断在前者为 \(\epsilon/(1-x)\)，后者为 \(\epsilon/x\)。以各自的单位 t 作 FP 时须加回
\[
 B_*\int_0^1[1+(1-x)^2]\ln\frac{x}{1-x}\,dx=-\frac{B_*}2.
\]
软端 x 趋零时夸克测量与其减项在 \(s_{25}=0\) 的 \(1/x\) 极已逐方向消失。胶子项保留的能量 x 消去软能量极，端点宽度修正至多为 \(\epsilon\) 乘对数幂。SS 不改变测量方向，故没有这一有限转移。

## 3 初级两腿与软反冲

此节 x,y 改为测得的两腿能量 \(x_a,x_b\)。PP 排序为 \(a,b,c=1,2,5\)，PG 为 \(1,5,2\)，PG 乘 2。定义
\[
 W=zxy,\quad m=1-x-y+W,\quad A=x-W,\quad B=y-W,\quad
 Z=\frac{mW}{AB},\qquad r=1-\frac{u}{m}.
\]
取 \(M=Q-p_a-p_b\) 静系的 \(t=z^*_{ac},v=z^*_{bc}\)。两者空间系数平方都为 \(1/4\)，内积为 \((1-2Z)/4\)。用
\(s_{ac}=rAt,\ s_{bc}=rBv,\ 2p_c\cdot K=rm\) 生成全部迹。先平均次级方向，剩 \(-g\) 迹 G。令
\[
 C=\operatorname{FP}\langle G\rangle,\quad
 J=\sum_{\text{共线方向}} \lim_{t_i\to0}t_i G,\qquad
 D=\frac{x^2 y^2 m}{48(1-r)(1-zx)}.
\]
G 的共线留数直接用[四维劈裂式](abrr_recoil.md)计算。係数 \(1/48\) 来自 \(1/32\)、探测对的 \(1/2\) 和次级平均 \(4/(3u)\) 去掉 \(1/u\)。使用 \((s_{15}s_{25})^\delta\) 作共同调节，角平均的常数项
\[
 C_\delta^{(0)}=C+J\ln\Lambda,\qquad
 \Lambda=\begin{cases}r^2ABZ&{\rm PP},\\ WrB&{\rm PG}.\end{cases}
\]
共线去极点时另一角变量取 Z。此处 PG 的 \(s_{15}=W\) 已定。定义 \(f=D r^2 C_\delta^{(0)}\)，\(j=D r^2 J\)。积分域为
\[
 0<x<1-u,\quad 0<r<r_m=1-u/(1-x),\quad
 y=\frac{1-x-u/(1-r)}{1-zx}.
\]
对 PP 的软端 \(r=0\)，令下标 0 表示取该端值，\(B_0=x^2 y_0^2 G_{\rm Born}/[24(1-zx)]\)，\(\ell=\ln(A_0 B_{\text{kin},0}Z_0^2)\)。这里 \(B_{\text{kin},0}=y_0-W_0\)。软流给 \(j_0=4B_0\)，\(f_{\rm soft}=4B_0(\ell+2\ln r)\)。

要保留软减项的有限系数，需要角平均到 \(\delta^1\)。复球坐标选两束为 0 和无穷，写
\[
 t=\frac{Z|w|^2}{D_w},\quad v=\frac Z{D_w},\quad
 D_w=1+|w|^2-2\sqrt{1-Z}\operatorname{Re}w,\quad
 d\omega=\frac{Z\,d^2w}{\pi D_w^2}.
\]
半径反演后两半相等。首个对数矩为
\[
 \int_0^1\frac{da}{a}\ln\frac{1+a+\sqrt{(1-a)^2+4Za}}2
 =\frac12[\zeta_2-\operatorname{Li}_2(1-Z)].
\]
用对数内的量 L 代换，\(a=L(L-1)/(L-1+Z)\)，积分界为 \(1,1+\sqrt Z\)，再用二对数反射和倍角式即得。故
\[
 \langle(tv)^{\delta-1}\rangle
 =\frac{2Z^{2\delta-1}}{\delta}
 [1+\delta^2\{\operatorname{Li}_2(1-Z)-\zeta_2\}+O(\delta^3)].
\]
初级天线同一调节的精确积分为
\[
 I_\delta(S)=S^{2\delta}\frac{(2+\delta)\Gamma(1+\delta)^2}
 {\delta^2(1+2\delta)\Gamma(1+2\delta)}.
\]
利用 \(r_m^{2\delta}/(2\delta)\) 取软项，双极直接与 \(I_\delta\) 相消。最终
\[
\begin{aligned}
 uD_{\rm PP}=\int_0^{1-u}dx\,\bigg\{&
 \int_0^{r_m}\frac{dr}{r}\,[f_{\rm PP}-f_{\rm soft}+2 f_{\rm PG}]\\
 &+2B_0\left[\frac{(\ell+2\ln r_m)^2}{2}+\operatorname{Li}_2(1-Z_0)-\zeta_2\right]\\
 &-B_0[6-2\zeta_2-6\ln W_0+4\ln^2 W_0]\bigg\}.
\end{aligned}
\]
标签 \(D_{\rm PP}\) 已含 PG。单极应为
\[
 \int dx\left[\int_0^{r_m}\frac{dr}{r}(j_{\rm PP}-4B_0+2j_{\rm PG})
 +2B_0(\ell+2\ln r_m)-B_0(-3+4\ln W_0)\right]=0 .
\]
其消去由固定 u 的局部减法保证。[求值器](../src/v20ab_pp.py)保留独立的数值检查，未用单极值反求常数。初算把天线的 \(x/y\) 项 Dirichlet 分母误写为 \(\Gamma(2+2\delta)\)，留下恰好负一份 Born 的单极，修正为 \(\Gamma(3+2\delta)\) 后九角均相消。
