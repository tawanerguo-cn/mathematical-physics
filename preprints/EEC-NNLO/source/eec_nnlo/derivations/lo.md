# 三体归一化与尺度

约定见 [conventions.md](conventions.md)。记 1、2 为初级夸克和反夸克，3 为胶子。在四维，树图自旋颜色缩并及取向积分给出
\[
\frac{d\sigma}{\sigma_0}=a C_F\frac{x_1^2+x_2^2}{(1-x_1)(1-x_2)}dx_1dx_2 .
\]
也可令下文 [bubble 计算](bubbles.md) 的有质量张量中 \(u\to0\) 得此式。任取两条腿，令其能量分数为 t,y，第三条为 2−t−y；换元绝对行列式为 1。质量壳和正能限制给出 \(0<t<1,1-t<y<1\)。由于 \(s_{ij}/Q^2=t+y-1\)，
\[
\delta(z-z_{ij})=ty\,\delta(1-t-y+zty)
=\frac{ty}{1-zt}\delta\!\left(y-\frac{1-t}{1-zt}\right).
\]
对固定开区间 z，该根对每个 t 都在物理单纯形内。记 \(L=1-zt\)，\(y=(1-t)/L\)，则去色的两种积分分别为
\[
I_{12}=\int_0^1dt\,\frac{(ty)^2}{2L}\frac{t^2+y^2}{(1-t)(1-y)},\qquad
I_{13}=I_{23}=\int_0^1dt\,\frac{(ty)^2}{2L}\frac{t^2+(2-t-y)^2}{(1-t)(t+y-1)}.
\]
将 t 换成 \((1-L)/z\)，只剩 L 的 Laurent 多项式，从 \(1-z\) 积至 1，每项原函数为 \(L^{k+1}/(k+1)\) 或 \(\ln L\)。相加得
\[
A(z)=C_F\frac{3-2z}{2(1-z)z^5}
 [3z(2-3z)+2(2z^2-6z+3)\ln(1-z)] .
\]
自检 \(z A/C_F\to 3/4\)，\(A(1/2)/C_F=64(3/4-\ln2)\)。与 [Dixon 等 1801.03219v2](https://arxiv.org/abs/1801.03219v2) p.1 (3) 乘以 2 相同。程序 lo.py 对小角增加保护位，独立积分两种原始有理核。tests/test_algebra.py 给出符号原函数复核。

若 \(L_\mu=\ln(\mu^2/Q^2)\)，\(b_0=\beta_0/2,b_1=\beta_1/4\)，则
\[
B_\mu=B+b_0L_\mu A,\quad C_\mu=C+2 b_0 L_\mu B+(b_1 L_\mu+b_0^2 L_\mu^2)A.
\]
特别 \(C_{ff,\mu}=C_{ff}-4 L_\mu B_f/3+4 L_\mu^2 A/(9C_F)\)。这些项来自按阶令总导数为零，不提供任何未知的有限角常数。
