# 非 singlet 最高味数的全角谱表示

此文的 \(A_0=A/C_F,B_f=[C_F T_F n_f]B,C_{ff}=[C_F(T_F n_f)^2]C\)，方括号表示取系数。取 \(Q^2=1\)。令 \(b=2/3,\ c=5/3\)。先对光子所连的初级夸克标号 1,2，次级对标号 3,4。此结果专用于矢量流和开区间。正能由下列每次二体分解的未来指向选支保证。

## 1. 最高味数为什么能闭合

电流两端在同一夸克线上提供 Born 电荷和。额外的两个独立味迹各至少消耗两个强顶点，连接该初级线至少再需两个顶点。恰好六个强顶点，连通图因而是同一条胶子线串两个横向夸克泡。单胶子味迹为零。若两个电流分属两条圈则给另一种电荷和；矢量流与两个胶子的圈在两种方向相加时由电荷共轭消失。交换同味夸克时，原来独立的两味求和减少一个；故在当前系数可用有标号异味直项并把次级味数取满。全味 S 项另见 [amplitudes.md](amplitudes.md)。

对开区间，两个泡都未切开时，出射无质量胶子上的裸自能无尺度，保留耦合反项。切开其中之一给四夸克，另一泡有振幅侧和共轭侧两种位置。相同时间样动量贯穿串联线，间断是乘积之差，不可把两个谱密度相乘。没有五体 RR 最高味数。两体末态仅进入端点。

### 维数正则化下的极点检验

定义 \(H_\epsilon(u,z)\) 为固定胶子虚度 \(u=k^2\) 时的初级三体产生及归一化的 \(k\to34\) 衰变测量函数，已把无量纲两体割泡标量提出。取归一化使 \(H_\epsilon(0,z)=A_{0,\epsilon}(z)\)。这一关系在 d 维成立，因为共线时探测器对一条次级腿的能量加权恰合并为母腿，两条次级腿彼此的关联落在零角，完整衰变张量积分与横向极化和成正比。自旋关联须先积分，不能简化为等方衰变。

一个裸泡插入因子为 \(-b T_F n_f a\, f(\epsilon)(-u-i0)^{-\epsilon}/\epsilon\)，其中
\[
f(\epsilon)=6e^{\gamma_E\epsilon}\Gamma(1+\epsilon)B(2-\epsilon,2-\epsilon)=1+c\epsilon+O(\epsilon^2).
\]
该式由 Feynman 参数积分 \(6\int_0^1[x(1-x)]^{1-\epsilon}dx\) 直接得到。设
\[
Q_\epsilon(v)=\frac{\sin\pi v}{\pi}\int_0^1u^{v-1}H_\epsilon(u,z)du ,
\quad Q_\epsilon(0)=A_{0,\epsilon}.
\]
先取收敛半平面再亚纯延拓。\(\sin\pi v\) 来自时间样两侧的相位差。两次插入出现 \(\sin(-2\pi\epsilon)\)，即一次切割乘 \(2\cos(\pi\epsilon)\)。带反项的答案为
\[
 B_f=\lim_{\epsilon\to0}\frac{b}{\epsilon}[Q_\epsilon(0)-f Q_\epsilon(-\epsilon)],\qquad
 C_{ff}=\lim_{\epsilon\to0}\frac{b^2}{\epsilon^2}
 [Q_\epsilon(0)-2f Q_\epsilon(-\epsilon)+f^2 Q_\epsilon(-2\epsilon)].
\]
依次是耦合二次反项、四体树级一次反项、四体单泡干涉。\(\beta_1\) 中没有 \(n_f^2\)。令 \(Q_\epsilon(0)=A_0+\epsilon A_1+\cdots\)，\(Q'_0(0)=q_1\)。三项的二重极点系数去掉 \(b^2\) 是 \((A_0,-2A_0,A_0)\)，单极点是 \((A_1,-2(A_1+cA_0-q_1),A_1+2cA_0-2q_1)\)。更高极点缺席。相加后包括 \(f''\) 和所有混合 \(\epsilon\) 导数的依赖都消去。此时才在四维计算
\[
 B_f=b\,\partial_v [e^{-cv}Q_0(v)]_{0},\qquad
 C_{ff}=b^2\,\partial_v^2 [e^{-cv}Q_0(v)]_{0}.
\]
实际检验见 tests/test_algebra.py。四维减除的接触项含 \(-\pi^2 A_0/3\)，丢失时间样相位会违反矩约束。对固定内部 z，可能的初级软、初级与胶子共线区域在 u→0 由测量的能量抑制及固定非退化夹角控制。下面的各变量积分在减除后仅有可积边界。还可用 mixed.md 的有理化及边界展开验证。对充分小的 ε，维数因子仅改变这些幂次 O(ε)，可在局部亚纯延拓后展开，端点分布不能作此交换。

## 2. 衰变张量与测量

记 \(A=1-x_1,B=1-x_2,S=1-A-B+u=s_{12}\)，\(r^\mu=p_3^\mu-p_4^\mu, X=2p_1\cdot r,Y=2p_2\cdot r\)。此处 A、B 表示传播子。\(k=p_3+p_4\)。剥离颜色、耦合后的初级线为
\[
 V^{\mu\alpha}=\gamma^\alpha\frac{\gamma\cdot(p_1+k)}B\gamma^\mu-
 \gamma^\mu\frac{\gamma\cdot(p_2+k)}A\gamma^\alpha .
\]
夹在外线之间，沿 k 或 q 缩并时两个图由 Dirac 方程相消。记光子极化求和后的胶子张量为 \(H^{\alpha\beta}=-\operatorname{tr}[(\gamma\cdot p_1)V^{\mu\alpha}(\gamma\cdot p_2)\bar V_{\mu}^{\ \beta}]/8\)。用 \(k\cdot r=0,r^2=-u\) 和四维 Clifford 代数得到
\[
 F=-g_{\alpha\beta}H^{\alpha\beta}=(AB-u)(A^{-2}+B^{-2})+2(1+u)S/(AB),
\]
\[
 G=\frac32(F-H_{rr}/u)=\frac34\left[(AB-u)(A^{-2}+B^{-2})+
 \frac{2(2+u)S+X^2+Y^2}{AB}-\frac1u\left(\frac XB-\frac YA\right)^2\right].
\]
次级自旋迹正比于 \(k_\alpha k_\beta-u g_{\alpha\beta}-r_\alpha r_\beta\)。\(\langle r_\alpha r_\beta\rangle=(k_\alpha k_\beta-u g_{\alpha\beta})/3\)，故 \(\langle G\rangle=F\)，平均用二体静止系的 \(d\Omega/(4\pi)\)。参见 src/check_trace.py、tests/test_nlo_ss.py。自旋平均后的割泡系数亦可由 \(\int_0^1 [x^2+(1-x)^2]dx=b\) 核对。

对有标号相空间，\(d\Phi_4=d\Phi_3\,du\,d\Phi_2/(2\pi)\)，\(\Phi_2=1/(8\pi)\)，三个能量变量的密度是常数。换成任意两个实测粒子 \(x_i=t,x_j=y\) 以及余对总质量 \(m=1-t-y+s_{ij}\) 时，可直接重排有标号相空间，\(dx_1dx_2du\,d\Omega_{34}/(4\pi)=dt\,dy\,dm\,d\Omega_{\rm rest}/(4\pi)\)。测量给出 \(s_{ij}=zty\)，绝对 Jacobian 为 ty，乘无序探测权重再得 \((ty)^2/2\)。积分域
\[
 0<t<1,\quad 0<y<(1-t)/(1-zt),\quad m=1-t-y+zty>0 .
\]
由 \(m\ge0\) 及此域保证剩余总能量正。于是 \(\pi Q_0(v)/\sin\pi v\) 是以下各项之和
\[
 \int dt\,dy\,\frac{(ty)^2}2
 \left[m^{v-1}F_{12}+4\langle u^{v-1}G\rangle_{24}+(zty)^{v-1}\langle G\rangle_{12}\right] .
\]
分别是 PP、PS、SS，重数 1、4、1。仅 PP 可直接用包容泡。将全部衰变产物换成单个有质量母粒子会删去 SS、改变 PS，参见 [Schindler 等 2305.19311](https://arxiv.org/abs/2305.19311) §2.2 (2.11) 后的测量近似。

## 3. 直接数值积分和解析解之间的映射

在 src/bubbles.cpp 中取 \(D=1-zt, A=1-t, y=Ar/D, U=zt A/D,V=t-U, J=t^2 A^2/(2D^3)\)。此处 \(r\in(0,1)\) 是标量。

* PP 写 \(\lambda=1-r\)，质量 \(u=A\lambda\)，核为 \(Jr^2F(A,1-y,zty,u)\)。
* PS 的 \(\lambda=s_{34}/(Ar)\) 是残余 24 静止系中 3 与 4 的 \((1-\cos\theta^*)/2\)，质量 \(u=Ar\lambda\)，核为 \(4Jr\langle G\rangle_\phi\)。在该系中用球面余弦定理得 \(B=U(1-\lambda)+(V+y)\lambda-2\sqrt{UV(1-r)\lambda(1-\lambda)}\cos\phi\)，\(X=2zty+u-B,Y=2Ar-A-u\)。\(\langle1/B\rangle=1/\sqrt\Delta\)，\(\langle1/B^2\rangle=\langle B\rangle/\Delta^{3/2}\)，\(\Delta=\langle B\rangle^2-4UV(1-r)\lambda(1-\lambda)>0\)。当 \(\lambda\to0\)，\(\langle G\rangle\to3[r^2+(1-r)^2]F(A,U,V,0)/2\)，且 \(4\int_0^1dr\,r(3/2)[r^2+(1-r)^2]=2\)。
* SS 的 \(u=Ur\)，无质量极点，\(du\) 的角色由实测 delta 承担。剩下 \(JrA\langle G\rangle/U\) 乘 \(u^v\)。保留 dy 中的 A。条件角方差 \(\operatorname{var}_\phi X=Su(1-w)[1-(2B-K)^2/V_s^2]/2\)，\(K=t+y,V_s^2=K^2-4u,w=(t-y)^2/V_s^2\)。由此还原 src/ss_reduce.py。首次试算将此方差扩大四倍，且换成 r 时少乘 A，均已由各向同性检验和独立自旋迹发现并修正，见 data/development.md。

前两条均用以下局部减除，对每个外点 \(u=u_*\lambda\)，记核为 T，
\[
\int_0^1\frac{d\lambda}{\lambda}(u_*\lambda)^v T(\lambda)
=\frac{T(0)}v u_*^v+\int_0^1\frac{d\lambda}{\lambda}(u_*\lambda)^v[T(\lambda)-T(0)].
\]
收集 \(v^{-1},1,v\) 系数 \(R,L,M\)，则去色 \(A_0=R,B_f=b(L-cR),C_{ff}=b^2[2M-2cL+(c^2-\pi^2/3)R]\)。这一写法独立于后续 GPL 求值。PP 见 ibp_pp，SS 见 nlo_ss，PS 见 mixed 及 endpoints_ps。均无拟合参数。
