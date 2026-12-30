# 从五体双轴传播子到只含 0 和 1 的角度微分方程

沿用 [v4r](v4r.md) 的 CDR 裸实项和第 1 节全部归一化。这里研究该文第 7 节的 26 对未得到 Laurent 数表的图中，初级发射 \(A_2,B_2\) 各与十项次级流 \(S,T\) 的干涉。外面只测 \(12,21\)，颜色为 \(C_F C_A T_F n_f\)。这些图存在软共线极点且有规范依赖。下文在足够大的实 \(h=1-\epsilon\) 上证明积分恒等式，再作亚纯延拓。没有将这个子集解释为独立的物理谱。

## 1. 角测量的有理矢量场

对任意无质量 n 体相空间，在 \(Q^2=1\) 沿第 i 条光线重标度 \(p_i\to e^\sigma p_i\)，再把总动量送回单位时间方向。总虚度变为 \(S=1+(e^\sigma-1)x_i\)。所有边变为 \(s'_{ab}=s_{ab}e^{\sigma(\delta_{ai}+\delta_{bi})}/S\)。相空间测度比为
\[
 J=e^{2h\sigma}S^{-nh}.
\]
这可由先取粒子 i，再作反冲衰变直接证明。\(x_i\) 权为 \(x_i^{2h-1}(1-x_i)^{(n-2)h-1}\)，变换为 \(e^\sigma x_i/S\)，反冲静系中的无量纲内变量及方向不变。

记 \(D_i=\partial_\sigma|_0,\ V=D_i/x_i\)。测量 \(t_{ij}=s_{ij}/(x_i x_j)\) 满足 \(V t_{ij}=t_{ij}(1-t_{ij})\)。对裸权 F 定义 \(I[F]=\int d\Pi_n F\delta(z-t_{ij})\)，则
\[
 \partial_z\{z(1-z) I[F]\}=I\left[\frac{D_iF+[(2h-1)+(1-nh)x_i]F}{x_i}\right].
\]
对任意阶 \(k\) 测量割，分布 \(\delta^{(k)}(D_{ij})\) 在积分内乘以 \((x_ix_j)^{k+1}\) 才是 \(\partial_z^k\delta(z-t_{ij})\)。若割定义为 \((-1)^k\delta^{(k)}(D_{ij})/k!\) 则需一并带上该因子。以上恒等式先在紧支撑角测试函数上证明，可递推至 k 阶。\(D_i\log s_{ab}=\delta_{ai}+\delta_{bi}-x_i\) 对两腿传播子无增幂。多腿传播子中部分含 i 的边求和一般不能整除原分母，所以这个公式单独使用不能闭合。以下用两个有限维分部积分消去这个障碍。

## 2. 用倾斜球面测度处理交叉传播子

令 \(x=x_1,y=x_2,R=zxy,m=1-x-y+R,A=x-R,B=y-R,U=1-y,V=1-x\)。在 \(345\) 静系里 \(t=2p_5\cdot M/m\) 服从 Beta\((2h,h)\)，\(u=s_{15}/(At),v=s_{25}/(Bt)\) 是相对两探测轴的半角正弦平方，轴间角为 \(Z=mR/(AB)\)。对 \(A_2\) 保留两个分母
\[
 s_{15}=Atu,\qquad s_{234}=V(1-tL),\qquad
 L=X+(1-X)v,\qquad \alpha=B/V,\quad X=1-\alpha.
\]
\(B_2\) 直接交换 \(1,2\)。其余角度用 [旧张量投影](../src/v4r_sector.py) 的 direction 积去 \(34\) 衰变，保留全部分母和 D。每一行记为
\[
 \frac{A^a B^b R^c m^M}{U^n V^d}
 \,\left\langle\frac{t^{j-1}(1-t)^g u^{p-1}v^q}{1-tL}\right\rangle .
\]
在 direction 的原始 \((a,b,c,M,j,p,q,g)\) 上要把 a 减一，d 在原 30 掩码个数上加一，n 是 29 掩码个数。这里已提出 \(A^{-1}V^{-1}\)。

\(p>0\) 时固定 v，代入 \(u=Z+(1-2Z)v+2\sqrt{Z(1-Z)v(1-v)}\,\xi\)，用 \(\langle\xi^{2l}\rangle=(1/2)_l/(h)_l\) 得 v 的多项式。\(p=0\) 时先用 \(1/u\) 倾斜测度并归一，常数 \(C=(2h-1)/(h-1)\)。新的球面平均满足
\[
 \frac{\langle v^n/u\rangle}{C}=\frac{(h)_n}{(2h-1)_n}\,{}_2F_1(-n,1;h;1-Z).
\]
证明可令 \(v=(1-Z)u+Z(1-u)+2\sqrt{Z(1-Z)u(1-u)}\,\xi\)。取 \(2l\) 个 \(\xi\)，余下的二项式按 \(u^i(1-u)^{n-2l-i}\) 展开。倾斜后的 \(u\) 为 Beta\((h-1,h)\)。收集 \(Z^{n-k}(1-Z)^k\) 得
\(\binom nk(h-1)_k(h)_{n-k}\,{}_2F_1(-k,k-n;h;1)/(2h-1)_n\)。
Vandermonde 求和后是
\(\binom nk(h)_n(h-1)_k/[(2h-1)_n(h)_k]\)。
这恰等于两个独立变量 \(v_0[1-(1-Z)b_0]\) 的矩，其中 \(v_0\) 为 Beta\((h,h-1)\)，\(b_0\) 为 Beta\((1,h-1)\)。紧区间矩确定测度。

下文用 \(\delta=1\) 表示已倾斜，\(\delta=0\) 表示普通平均。定义 \(a_0=2h-\delta,\ b_0'=h+g,\ r=\delta-h,\ Y=X+\alpha Z\)。Dirichlet 分拆立即给出
\[
 f(s)=\langle(1-sL)^{-a_0}\rangle_\delta=
 (1-s)^r(1-Xs)^r(1-Ys)^{-\delta}.
\]
也可把上式按 s 展开，用已证明的角矩逐项检查。此处 \(Y\) 只在倾斜时出现。

## 3. 整数移位的封闭约化

角矩中若有 \(v^q\)，用 \(\alpha t v=1-Xt-(1-tL)\) 逐次降 q。无分母项为普通 Beta 矩。剩余径向权为 \(t^{a_0-1+j'}(1-t)^{b_0'-1}\)，\(j'=j\) 或 \(j-1\) 再减去消去 v 所需次数。正移位用 \(t^{j'}=[1-(1-t)]^{j'}\) 降为零。对 \(j'=-k\le0\)，令
\[
 \lambda=a_0+b_0'-2-k,\quad W_0(s)=(1-s)^\lambda,\quad
 W_c(s)=s^{c-1}\int_s^1 du\,u^{-c}(1-u)^\lambda.
\]
下标 0 特指源项，不能把 c 设为零。定义 \(F_e(P)=\int_0^1 W_e(s)f(s)P(s)\,ds\)。带分母的角矩等于
\[
 \frac{C^\delta\Gamma(a_0)\Gamma(b_0')}{B(2h,h)\Gamma(\lambda+1)}
 \begin{cases}
 F_0(1),& k=0,\\
 \displaystyle\sum_{l=1}^k\frac{(-1)^{k-l}}{(k-l)!(l-1)!}\, F_{a_0-l}(1),&k>0 .
 \end{cases}
\]
因为 \(W_c\) 的 n 阶矩为 \(B(n+1,\lambda+1)/(n+c)\)，对 \(1/(n+a_0-k)_k\) 作部分分式就得到原积分。由此负移位也不产生新的积分维数。

## 4. 至多六维的角系统

写 \(x_0=1,x_1=X,x_2=Y,H_i=(1-x_i s)^{-1}\)，普通平均删去末项。源块指数为 \(\rho=(r+\lambda,r,-1)\)，\(\mu=1\)。带 \(W_c\) 的块为 \(\rho=(r,r,-1)\)，\(\mu=c\)。记 \(S(P)=0\) 或 \(F_0(P)\)，分别对应两块。对总导数 \((s W_e f P)'\) 积分，得到
\[
 0=(\mu+\sum_i\rho_i) F_e(P)+F_e(sP')
      -\sum_i\rho_i F_e(H_i P)-S(P).
\]
用 \(P=1\) 消掉 \(H_0\)，用 \(P=H_j\) 消掉 \(H_j^2\)。混合乘积用
\(H_iH_j=(x_i H_i-x_j H_j)/(x_i-x_j)\)。
对 \(P=1,H_1,H_2\)，有
\[
 \partial_{x_i} F_e(P)=
 \frac{\mathbf 1_{P=H_i}-\rho_i}{x_i}\,F_e[(H_i-1)P],\quad i>0 .
\]
因此按源块在前，每块按 \(1,H_1,H_2\) 排列，得到封闭系统。[实现](../src/v7ward.py) 与 [独立留数构造](../src/v7ward_z.py) 在符号变量上严格一致。[自动检查](../tests/v7ward_test.py) 验证零曲率及仅有 \(X,1-X,Y,1-Y,Y-X\) 五个 dlog。秩是上界，未证明最小性。

在 \(X=Y=0\) 取实解析支。若只保留 \((1-s)^r\) 和 \(W_e\)，相应 n 阶矩为
\[
 M_0(n)=B(n+1,\lambda+r+1),\quad
 M_c(n)=\frac{B(n+1,\lambda+r+2)}{\lambda+1}
 {}_3F_2\!\left(\begin{matrix}\lambda+2-c,1,\lambda+r+2\\
 \lambda+2,\lambda+r+3+n\end{matrix};1\right).
\]
后式由 \(W_c=(1-s)^{\lambda+1}{}_2F_1(\lambda+2-c,1;\lambda+2;1-s)/(\lambda+1)\) 得出。求矩也可用
\((n+c)M_c(n)=(n+c+r+1)M_c(n+1)+B(n+1,\lambda+r+2)\)。
源块与无源块的第一式分别取对应权，不能重复乘 \((1-s)^\lambda\)。

## 5. 直接消掉两层能量积分

令 \(x=(1-w)/(1-zw),\ y=w\alpha\)。则 \(\alpha,w\in(0,1)\)，\(Z=zw(1-\alpha)/(1-zw\alpha)\)，\(X=1-\alpha,\ Y=(1-\alpha)/(1-zw\alpha)\)。角系统的五个 dlog 都落到下列单项和 z 上。计入 \((xy)^{2h}m^{2h-1}dx\,dy\) 的能量权后，取
\[
 \mathbf f=\alpha^P(1-\alpha)^Q w^U(1-w)^V(1-zw)^T
 (1-w\alpha)^L(1-zw\alpha)^J\,\mathbf F,\qquad
 \int_0^1\!\frac{dw}w\int_0^1\!\frac{d\alpha}\alpha\ \mathbf f .
\]
此节 U,V 只表示指数。对第 2 节的行，初始指数及外置因子为
\[
\begin{split}
 P&=2h+b+c+1,\quad Q=2h-1+M,\quad U=4h+b+c+M-d+1,\quad V=2h+a+c,\\
 T&=-4h-1-a-b-c-M+d,\quad L=-n,\quad J=a,\qquad
 \text{外置因子}=z^c(1-z)^{2h+b+M-d}.
\end{split}
\]
第 3 节的 \(1/\alpha,X,Z,1-Z\) 都是这些因子的整数幂乘积，因此只需逐行移位。无角分母项用一维常数列 \(\mathbf F=1\)。恢复物理行时还要乘 [v4r](v4r.md) 第 4 节的 \(\mathcal N\)、原始迹的行系数及第 3 节的角归一化。

设其中一层积分变量为 t，其余参数统称 u，且
\[
 d\mathbf f=[\Omega(u)+\sum_i R_i\,d\log(t-a_i(u))]\mathbf f,\quad
 \mathbf J_i=\int_0^1 \frac{\mathbf f\,dt}{t-a_i}.
\]
在足够大的 h 上，前面两端的幂保证 \(\mathbf f/(t-a_i)\) 端值为零。对 \(\partial_t[\mathbf f/(t-a_i)]\) 作分部积分，消去参数导数产生的二重极点，再作部分分式，得到
\[
 \boxed{d\mathbf J_i=\Omega\mathbf J_i+
 \sum_{j\ne i} R_j\, d\log(a_i-a_j)(\mathbf J_i-\mathbf J_j)}.
\]
不要求 \(R_i\) 彼此对易。先积 \(\alpha\)，根为 \(0,1,1/w,1/(zw)\)。注意 \(d\log(1-w\alpha)=d\log w+d\log(\alpha-1/w)\)，首项归到 \(\Omega\)。根差仅引入 \(w,1-w,1-zw,z,1-z\)。再积 w，根为 \(0,1,1/z\)。角变量回到唯一的 z，系统成为
\[
 d\mathbf I=(L_0\,d\log z+L_1\,d\log(1-z))\mathbf I.
\]
[system](../src/v7ward_z.py) 给出可直接生成的两块常矩阵，输入可取多项式或精确有理数。根按上述次序，最外层 w 根在先，其次为 \(\alpha\) 根，最后按角系统顺序。目标取两层的零根分量。每一项维数不超过 \(3\times4\times6=72\)。共振或线性依赖不影响该恒等式，不能由此声称有 72 个线性独立主积分。只出现 0、1、无穷三个正则奇点也不能单独证明所有维数展开项都可化为 HPL。

## 6. 小角边界与级数

外置幂先剥离，原点的物理解是 Taylor 支。对 \(|z|\le r_*<1\)，有 \(|Y|\le(1-\alpha)/(1-r_*\alpha)\)，\(1-|Y|\ge(1-r_*)\alpha\)。角积分的端面和两个能量端面上，在足够大的 h 时有共同可积上界。对固定 Taylor 阶，展开有 \((1-Ys)^{-\ell}=(1-zw\alpha)^\ell(1-Xs-zw\alpha)^{-\ell}\)。其余 \(1-zw\) 与 \(1-zw\alpha\) 的幂直接按二项式展开。将各根的核写成
\[
 \frac1\alpha,\quad-\frac1{1-\alpha},\quad
 -\frac w{1-w\alpha},\quad-\frac{zw}{1-zw\alpha}
\]
及 \(1/w,-1/(1-w),-z/(1-zw)\)。固定 z 阶，每一项只剩
\[
 \sum_{n,k\ge0}\frac{(\nu)_n(g)_k}{n!\,k!} M_e(n)
 B(p+k,q+n) B(u+k,v).
\]
这里 \(-\nu\) 是 \(1-Xs\) 的最终指数，\(-g\) 是 \(1-w\alpha\) 的最终指数。\(p,q,u,v\) 是 \(\alpha,1-\alpha,w,1-w\) 最终幂加一。所有整数移位见 [initial](../src/v7ward_z.py)。对于大实 h 和固定阶，求和可用正项积分或绝对可积性证明，其他维数取分区减除后的亚纯延拓。该边界公式没有声称在 \(h=1\) 直接求和收敛。

设 \(\mathbf I=\sum_{k\ge0}\mathbf b_k z^k\)。则
\[
 (k-L_0)\mathbf b_k=-L_1\sum_{j<k}\mathbf b_j.
\]
凡有非负整数共振的阶都要用上面的边界公式。其余阶递推，之后可在 \(0<z<1\) 的重叠 Taylor 圆盘上传输。特别要避免把原点正则当成唯一边界。

## 7. 实际消元和独立验证

1. [二十组原始迹](../results/v7ward.json) 在 \(x=.38,y=.29,z=.725,h=6.25\) 积分整个反冲衰变，包括 t。原始传播子振幅方向积分的离散从 \((10,10)\) 加密到 \((18,16)\)，最大 \(|差|/(1+|参考|)\) 由 \(1.26\,10^{-6}\) 减至 \(1.55\,10^{-8}\)。角系统在非整数 h 下由 Taylor 点输运至另一点，最大绝对差 \(9.58\,10^{-14}\)。角积分核与原始迹共用物理输入。
2. 全角算例取 \(A_2 S_{La}\) 的 direction 行 \([1,0,1,-1,-1,0,0,-1]\)，原始传播子为 \(s_{34},s_{234},s_{15},s_{35},s_{345},s_{1345}\)。去掉分子系数、全局归一化、外置 \(z(1-z)^{2h-2}\) 和第 3 节角归一化后，取第 5 节矩阵的首组第四分量。这里 \(a=0,b=0,c=1,M=-1,n=d=1,\lambda=3h-5,c_{\rm weight}=2h-2\)。在 \(h=623/100\) 实际生成 72 维矩阵，初次只指定原点值会在 k=1 遇到奇异系统。已独立求出一级系数，并在 k 大于 1 时使用矩阵求解。[高精度计算](../src/v7ward_ball.py) 采用两组工作精度、边界截断和 Taylor 阶，取中点继续。边界的 \(M_c(n)\) 倒推在 \(\max(8N,4096)\) 取零，误差随该截断增大而消失。没有将球运算本身的舍入半径当成截断误差。
3. [九角比较](../results/v7ward_z.json) 的直接路径在 \(\alpha,w,t,u,\xi\) 五个原始变量上分别做 Gauss–Jacobi 求积，保留 \(1/(1-tL)\) 和极轴上的 \(1/u\)。最后一项吸收到 u 的权中。大角另作 \(w=(1-\omega)/(1-z\omega)\)。在 \(z=1/2\) 剥因子主积分为 \(6.694498672615756\,10^{-17}\)。两组递推最大相对变化 \(1.11\,10^{-11}\)，30 节点直积与较高精度递推最大相对差 \(1.02\,10^{-13}\)，均在 0.99。该检验只对一条标量主积分做到两层能量积分和数值递推。

本页的数值全角算例限于一个标量行。随后已对该行独立[提取物理 Laurent 系数](v7ward_laurent.md)，并对[二十对干涉的共同基](v7ward_shared.md) 完成全部行的约化和复维数输运。[另外六对](v7ward_six.md) 已有双质量方向算符，尚未得到它们的物理 Laurent 系数。完整 PP 与整色红外有限和仍有缺口。

~~~bash
python src/v7ward.py --full
python src/v7ward_ball.py
python tests/v7ward_test.py
~~~
