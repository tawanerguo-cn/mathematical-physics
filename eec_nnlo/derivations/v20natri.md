# FAf 的三共线径向留数

每一行 R、S、D 乘 \((s_{Q\bar Q}/H_I)^\nu\)，其中 \(H_I\) 是该行保留系统的质量平方。取 \(\nu=-2b\) 的留数，去掉硬三体胶子母腿的 \(\mathcal L[1]\)，[结果](../results/v20natri.json) 为
\[
 \boxed{\displaystyle \tau(b)=\frac1b+\frac{4\pi^2-21}{9}
    +b\,\frac{192-312\zeta(3)-49\pi^2}{54}+O(b^2).}
\]
这里 \(b=-\epsilon\)，已含 \(k^2=e^{-2\gamma_E b}/\Gamma(1+b)^2\)。若求原来未加调节因子的三共线径向积分，它的分母为 \(2b\)。

[程序](../src/v20natri_build.py) 在原 RRq 迹中取 FAf，固定标签 2、3 为两条次级费米子，4 为胶子。把次级对排在三共线簇前两位，只平均对内互换和两外腿互换。乘三补回胶子位置选择的重数。[三共线核](../results/v20natri_g.json) 的三种循环置换平均与原 [全对称结果](../results/v9factor.json) 交叉相乘完全相等。

在径向留数处，角和能量均可任取一个整体尺度。由[三共线测度](v20angtri.md)，母腿因子为 \(L_i^{2b+\nu}=1\)。固定次级对的总能量为 1，两费米子的能量分别为 \(x,y=1-x\)，胶子能量为 \(t\)，记 \(L=xy\)。固定两费米子角距平方为 1，胶子相对坐标为 \(w\in\mathbb R^{2h}\)，\(h=1+b\)。

定义
\[
 U=w^2,\quad V=(w-\hat e)^2,\quad \rho=(w-y\hat e)^2,\qquad
 Q=xU+yV=\rho+L,\qquad d\mu=\Gamma(h)\,d^{2h}w/\pi^h .
\]
此时测度是 \(k^2 L t^{1+2b}P^{-2h}dx\,dt\,d\mu\)，R、S、D 三行的 \(P\) 分别为 \(1+t,1,t\)。记 \(c=e^{-\gamma_E}\)，另给 R 和 D 乘 \(t^{-\delta}\) 处理两行在 \(t\to\infty\) 处互消的对数发散。下式取无尺度角积分为零，带尺度项用解析延拓。

## 两个软投影

设 \(p_f=1-2L/h\)。带符号的单软核为
\[
 -\frac{p_f}{L t^2}\left[\frac{e^{-ct/x}}U+\frac{e^{-ct/y}}V
                    -\frac{e^{-ctQ/L}}{UV}\right].
\]
前两项没有角尺度。末项先积分 \(t\)，得到 \(\Gamma(2b)c^{-2b}L^{2b}/(UVQ^{2b})\)。以 \(\hat e\) 为中心反演使新半径平方为 \(l=U/V\)，雅可比的 \(V^{2h}\) 完全相消。剩余径向积
\[
 \int_0^\infty l^{b-1}(xl+y)^{-2b}dl=L^{-b}\mathrm B(b,b)
\]
给出 \(\tau_{-S}=\mathrm B(h,h)(1-1/(3+2b))/b^2\)。

双软核为 \(-2e^{-c/t}[L/Q-L^2(U-V)^2/Q^2]/L^2\)。利用
\(\langle(U-V)^2\rangle=(x-y)^2+2\rho/h\) 得
\[
 \tau_{-D}=-2k^2\Gamma(h)\Gamma(-b)\Gamma(\delta)c^{-\delta}
 \int_0^1 L^b[h-2(1+2b)L]\,dx .
\]
因 \(\Gamma(\delta)c^{-\delta}=1/\delta+O(\delta)\)，这行的常数为零。
## 真实三共线核

以 \(z=t/(1+t),s=1-z,M=L/z\) 参数化。将三共线核 [代入](../src/v20natri_r.py)
\((s_{01},s_{02},s_{12},x_0,x_1,\epsilon)=(L,xtU,ytV,xs,ys,-b)\)，外部 \(t\) 权为 \(Lz^{1+2b-\delta}s^{-1+\delta}ds\)。记
\(g=\Gamma(h)\Gamma(1-b),W=1-sy,T=yz/W\)。
角积分中有
\[
 \int\frac{d\mu}{(\rho+M)^2}=gM^{b-1},\qquad
 \int\frac{d\mu}{\rho+M}=-g M^b/b.
\]
高次分子用各向同性收缩，二阶矩为 \(\langle[(w-y\hat e)\cdot\hat e]^2\rangle=\rho/(2h)\)。再将 \(1/(UV)=(y/U+x/V)/Q\) 拆开，交换 \(x,y\) 后只需计算
\[
 I_1(M)=\int\frac{d\mu}{U(\rho+M)}
   =g y^{-1}z^{1-2b}W^{2b-1}B_T(b,b),\qquad
 I_2(M)=-\partial_M I_1=\frac{(1-2b)I_1+gM^{b-1}}{M+y^2}.
\]
其中 \(B_T\) 是未正则化的不完全 Beta 积分。\(I_1(L)\) 取 \(z=1\) 即可。

约分后除 \(g\,s^\delta z^{-\delta}\) 外的角结果是 34 个有理单项式，分别乘
\((Lz)^b,bW^{2b}B_T(b,b),bz^{2b}B_y(b,b)\) 之一。第二支还有一个 \(W^{-1}\)。利用
\(\partial_y B_T=z^bL^{b-1}W^{-2b}\) 分部得
\[
 b\int_0^1 y^n W^{2b-1}B_T\,dy
 =s^{-n-1}\sum_{j=0}^n(-1)^j\binom n j\frac{b}{j+2b}
  \left[-z^{j+2b}B(b,b)+z^b\sum_{l=0}^j\binom j l(-s)^l B(b+l,b)\right].
\]
第三支直接得 \(b\int_0^1 y^nB_y\,dy=b[B(b,b)-B(n+1+b,b)]/(n+1)\)。

[末层](../src/v20natri.py) 合并为 13 项
\[
 \tau_R=k^2 g B(b,b)\sum_{m,n,k'} c_{mnk'}(b)
             B(m+\delta,n+k'b-\delta).
\]
在 \(m=0\) 取 \(1/\delta-\gamma_E-\psi(n+k'b)\)。提出公共因子后，\(1/\delta\) 系数为
\(-2(1+b)/[(1+2b)(3+2b)]\)，恰消双软投影。最后加单软投影，\(b^{-2}\) 消失。

[交叉检验](../src/v20natri_check.py) 对带标号核直接做径向和极角积分，在三组非整数 \(b\) 比较，最大缩放差 \(3.8\times10^{-13}\)。对 \(y\) 的不完全 Beta 矩另行积分，最大缩放差 \(1.4\times10^{-15}\)。[数值记录](../results/v20natri_check.json) 同时保留原值与解析化简值。
