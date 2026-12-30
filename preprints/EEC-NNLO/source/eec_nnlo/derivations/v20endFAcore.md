# 交叉的 012、023 和四体质量，未测腿 3 没有角极点

[原始表](../results/v20jet4_rows.jsonl.gz) 中从零开始编号的 60 至 63 组有内部质量
\(A=s_{012},B=s_{023},H=s_{0123}\)，它们的乘积为 \(ABH^k\)。
各组的 \((k,J)\) 依次是 \((1,\varnothing),(1,\{7\}),(1,\{13\}),(2,\varnothing)\)。
角极点 \(d_{03}\) 或 \(d_{23}\) 留在 [单独的谐和参数计算](v20endFApole.md)。
以下取 \(b=-\epsilon,h=1+b\)，使用 [喷注相空间](v20k2.md) 的 \(K_{3q;4}\) 归一化。约定 \(x_0+x_2=1\) 的射影规范
\[
 x_0=t,\quad x_1=R,\quad x_2=Y=1-t,\quad x_3=S,\quad T=1+R+S.
\]
第 \(i\) 腿的整数能量幂是输入的 \(X_i+1+\mathbf 1_{i=0,1}\)，另有
\((tYRS)^{2b}T^{-5-8b}\)，以及 \(J\) 指定的 \((1+R)^{-1},(1+S)^{-1}\)。
横向坐标是 \(0,e,u,w\)，\(e^2=1\)，\(D=u^2,E=(u-e)^2\)，
\(A(r)=tYD+rt+rY E\)。

## 两次角积分

先对 \(H^k,B\) 作合并，令 \(0\le \beta<\infty,\ r=R/(1+\beta)\)。配方给出
\[
 H+\beta B=S G\left(w-\frac{Yu+re}{1+r}\right)^2+\mu A(r),
 \qquad G=\frac Rr(1+r),\quad \mu=\frac Rr\frac{1+r+S}{1+r}.
\]
对平移后 \(w\) 的正整数次幂用旋转对称性，\(2l\) 次矩分母是 \(2^l(h)_l\)。
径向因子与 \(A(R)\) 再用 \(\theta\in[0,1]\) 合并，\(C=r+(R-r)\theta\)。一个 \((w^2_{\rm shift})^l\) 的径向项给出
\[
 (h)_l\,\frac{\Gamma(n-b)}{\Gamma(k)}(SG)^{-1-l-b}
 \mu^{1-n+b}(1-\theta)^{n-2-b}A(C)^{b-n},
 \qquad n=k+1-l .
\]
此处角测度暂用 \(d^{2h}w/\pi^h\)。\(n=0\) 用解析延拓，程序把 \(-1/b\) 单独保留。

第二个角的一般式为
\[
 Q=w_0+u_0 D+v_0 E,\qquad (w_0,u_0,v_0)=(t,tY/C,Y),\qquad
 \mathfrak I[f]=\frac{2b\Gamma(1-b)}{\Gamma(1-2b)}
 \int\frac{d^{2h}u}{\pi^h}\,f Q^b .
\]
令 \(a=u_0+v_0,\ c_D=w_0+v_0,\ c_E=w_0+u_0,\ V=aw_0+u_0v_0,\ z_D=v_0^2/(a c_D),z_E=u_0^2/(a c_E)\)。
定义
\[
 X=(V^2/a^3)^b,\quad
 Y_D=\mathfrak I[D^{-1}]=(c_D^2/a)^b\,{}_2F_1(b,-2b;1+b;z_D),
 \quad Y_E=\mathfrak I[E^{-1}],\quad W=\mathfrak I[1/(DE)].
\]
交换 \(u_0,v_0\) 即得到 \(Y_E\)。
\(\theta_z\, {}_2F_1(b,-2b;1+b;z)=b[(1-z)^{2b}-{}_2F_1(b,-2b;1+b;z)]\)，
故
\[
 \frac{dY_D}b=X\,d\log z_D+Y_D\,d\log(c_D^3/v_0^2).
\]
另有
\[
 \frac{dW}b=W\,d\log w_0+(3Y_D-X)d\log(c_D/w_0)
 +(3Y_E-X)d\log(c_E/w_0).
\]
最后一式直接由 \(\partial_{w_0}Y_D=b(3Y_D-X)/c_D\) 和 \(Q\) 的线性关系推出。
\(x=t/Y\to0\) 时，\(X,Y_E\) 都取 \([x(1+C)/C]^{2b}\) 主支，
\(Y_D\) 取 \(L=\Gamma(1+b)\Gamma(1+2b)/\Gamma(1+3b)\)，
\(W\) 取 \(3L+[x(1+C)/C]^{2b}\)。前一项来自固定 \(u\) 的无质量泡，后一项来自 \(u-e=O(\sqrt x)\)。
按 \(x,C\) 次序取切向常数为 \((1,L,1,3L)\)。

归约 \(I_{m,n}=\mathfrak I[D^{-m}Q^{-n}]\) 时，沿 \(u\) 分部积分得到
\[
 aI_{m-1,n}=c_D I_{m,n}+\frac{2h-2m-n+1+b}{n-1-b}I_{m,n-1}.
\]
\(I_{0,n}=-\frac{(-2b)_{n-1}}{(1-b)_{n-1}}a^{n-2}V^{1-n}X\)。
\(m=2,n=0\) 用含 \(\tau^{b-2}(1-\tau)(1-z_D\tau)^{2b-1}\) 的欧拉积分，分部积分消去最低次幂。[角程序](../src/v20endFAang.py) 还包括 \(D,E\) 同时带一次逆幂时利用 \(Q\) 作递推的分支。

## 五条射线

用 \(R=C(1+U),r=C/(1+V_0)\)，则
\[
 dR\,d\beta\,d\theta=\frac{(1+U)(1+V_0)}{U+V_0+UV_0}\,dC\,dU\,dV_0.
\]
角函数以外的非整数因子是
\[
 \left[\frac{(tY)^2 R^2 SC \,[(1+V_0)(1+S)+C](U+V_0+UV_0)}
 {T^8 (1+V_0+C)^2 U}\right]^b.
\]
\(x\) 与 \(S,U,V_0\) 各自的联络相互独立，最后才在 \(C\) 上作张量积。\(x\) 的输出秩为 12。能量部分的秩为 21，\(J=(13)\) 时为 30。
[有理归约](../src/v20endFAred.py) 对前四条射线处理高阶极点并保留倾斜端点常数。最后的核只有 \(C,\ 1+C,\ 1+2C\)，变成 \(z=C/(1+C)\) 后是 \(0,1,-1\)。
[末层输运](../src/v20endFAtransport.py) 用广义零空间投影和逆算子处理两个端点，并核对每阶总导数。它还在最后一条射线上检查有理部分的前两阶对所有简单极点均为零，故权六的欧拉和已经足够。
提出每条射线的 \(b^{-1}\) 及两个角归一化后，公共系数为
\[
 \frac{4e^{-3\gamma_E b}\Gamma(1-2b)}{(1+b)\Gamma(1+b)b^7}.
\]

[程序入口](../src/v20endFAred.py) 的 `red1(index,color)` 先输出有理投影，[末层](../src/v20endFAtransport.py) 的 `integrate(index,color)` 给出精确式。编号增加 1000 时读取由 \(d_{03}\) 或 \(d_{23}\) 抵消而落入本类的额外分子。这些分子与原始无极点项分别记录。
