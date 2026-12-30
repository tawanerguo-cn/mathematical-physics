# 矩形主积分从七个正射线降到六个一维矩

[四边形的第四条极边](v20rfcycles.md)出现时，剩余标量积分只需一张六维矩表。下文给出任意角幂的有限递推。它先在一般维数成立，再展开到所求的 Laurent 阶。式 (2) 的积分用于推导。[程序](../src/v20rfbox6.py)求系数时只做有理运算和固定的多重 ζ 值代换。

## 1　结果

仍记 \(b=-\epsilon\)，K 等于开角谱的 16 倍。设 \(i,j\ge0,\ N=i+j\)。令 \(K_{ij}\) 为[原矩形标量](v20jfull.md)乘以 \((x_0/\Sigma)^i(x_1/\Sigma)^j\) 后的值。设
\[
 f(x)={}_2F_1(b,b;1+b;x),\quad
 g_{ij}(x)={}_2F_1(-1-3b-i,-1-3b-j;1+b;x).
\]
则
\[
\begin{split}
 K_{ij}={}&\frac{8e^{-3\gamma_E b}}{(1+b)b^4}
 \frac{\Gamma(2+4b+i)\Gamma(2+4b+j)
       \Gamma(3+2b+i)\Gamma(3+2b+j)}
      {\Gamma(4+8b+N)\Gamma(4+7b+N)}\ I_{ij},                 \tag{1}\\
 I_{ij}={}&\int_0^1 x^b f(x)^2 g_{ij}(x)\,dx .               \tag{2}
\end{split}
\]
在 \(z^{N-1+3b}\) 上，三种纯规范色的这一块为
\[
 \boxed{\ (1,-3/2,1/2)
 \left(2+4b+\frac{b^2}{2}-b^3+\frac{b^4}{2}\right)
 \sum_{i+j=N}{N+1+3b\choose i}{N+1+3b\choose j}K_{ij}\ }.      \tag{3}
\]
(3) 仅包括在四个角分母和总质量分母上同时取商后的项。消去一条角边的三边项、消去总质量的泡图另计。本页的求和半径也只针对这一块。

## 2　两个独立单纯形的 Mellin 卷积

取 [scalar](../src/v20jfull_box.py) 的两个区域之和，恢复两个独立正变量 \(a_l\ (l=2,3)\)。两份单纯形坐标分别记为 \(p_l,q_l\)，\(p_0=1-p_2-p_3,\ q_0=1-q_2-q_3\)。置
\[
 S=1+\frac{p_2}{a_2}+\frac{p_3}{a_3},\quad
 H=1+q_2 a_2+q_3 a_3,\quad P=4+7b+N,\quad Q=3-2b .
\]
测量腿的份额是 \(X p_0/S,(1-X)q_0/S\)。规范中 \(X\) 有权 \(X^{1+4b+i}(1-X)^{1+4b+j}\)，积掉得 Beta 函数。剩下的核为
\[
 \frac{p_0^{2+2b+i}q_0^{2+2b+j}}{S^P H^Q}
 \prod_{l=2,3}p_l^{b-1}a_l^{-b}\,dp_l\,dq_l\,da_l .
\]
此时外因子是 \(8e^{-3\gamma_E b}\Gamma(Q)/[(1+b)\Gamma(1+b)]\) 乘上述 Beta 函数。这里 \(p_l\) 有非整幂，\(q_l\) 上没有同样的幂。

取 \(0<b<1/4\)，令 \(0<\Re s_l<b,\ u=s_2+s_3\)，对 \(S^{-P}\) 的两项 \(p_l/a_l\) 取 Mellin 反演。先积 \(a_l\)，再积两单纯形，常数因子为
\[
 \frac{\Gamma(3+2b+i)\Gamma(3+2b+j)}{\Gamma(P)\Gamma(Q)}.
\]
余下双竖线积分的被积函数为
\[
 L(s_2)L(s_3)
 \frac{\Gamma(P-u)\Gamma(1-u)}
 {\Gamma(3+4b+i-u)\Gamma(3+4b+j-u)},\qquad
 L(s)=\Gamma(s)\Gamma(b-s)^2\Gamma(1-b+s).
\]
其中 \(1-u=Q-2(1-b)-u\)，两套单纯形各贡献一份 \(\Gamma(b-s)\)。在上述竖线上各实积分绝对收敛，Gamma 因子沿虚方向指数衰减。用 Gauss 在 1 的求和公式，后一个比值等于
\[
 \frac1{\Gamma(1+b)}\int_0^1 (1-x)^{-u}x^b g_{ij}(x)\,dx .
\]
两条竖线现在独立。将 L 拆成 \(\Gamma(s)\Gamma(b-s)\) 和 \(\Gamma(1-b+s)\Gamma(b-s)\)，乘法卷积给
\[
 \int\frac{ds}{2\pi i}L(s)(1-x)^{-s}
 =\Gamma(b)\int_0^1\frac{t^{b-1}}{(1-xt)^b}\,dt
 =\frac{\Gamma(1+b)}{b^2} f(x).
\]
把这些因子相乘即得 (1)。原点附近的式子都按 b 的亚纯延拓理解。即使直接给 \(g_{ij}\) 写 Euler 积分会碰到负的端点指数，上述 Mellin 证明也不需额外的有限部规定。

## 3　初值只含普通多重 ζ 值

记 \(\theta=x\partial_x,\ h_x=(1-x)^{-b},\ c=1+b\)。先取两个 Gauss 上参数均为 \(-3b\)，对应函数记 \(g\)。此时 \(\theta f=b(h_x-f)\)。六维列
\[
 Y=x^b (f^2,fh_x,h_x^2)^T\otimes (g,\theta g/b)^T
\]
满足 \(\theta Y=b(A+xB/(1-x))Y\)，其中
\[
\begin{split}
 A={}&
 \begin{pmatrix}-1&2&0\\0&0&1\\0&0&1\end{pmatrix}\otimes{\bf1}_2+
 {\bf1}_3\otimes\begin{pmatrix}0&1\\0&-1\end{pmatrix},\\
 B={}&\operatorname{diag}(0,1,2)\otimes{\bf1}_2+
 {\bf1}_3\otimes\begin{pmatrix}0&0\\9&-7\end{pmatrix}.
\end{split}
\]
原点的解析初值为 \(\lim_{x\to0}x^{-b}Y=(1,0,1,0,1,0)^T\)。这个向量是 A 的本征值 1 的本征向量。令 \(H_w\) 采用正核 \(dx/x,dx/(1-x)\)，纯零词为相应的对数除以阶乘。解的第 k 阶为长度 k 的词乘同序的矩阵积作用在初值上。目标是 \(\int_0^1 Y\,dx\)。记 \(D(w)=\int_0^1 H_w(x)dx\)，有
\[
 D(\varnothing)=1,\qquad
 D(0w)=H_{0w}(1)-D(w),\qquad D(1w)=D(w).
\]
分别以 x 和 \(x-1\) 作原函数分部即可。右端值由 [shuffle、stuffle 与对偶](../src/v20mzv.py) 求出，程序中 \(dx/(x-1)\) 的每个字母 1 要再乘一个负号。把第二列分量的 b 乘回，得到一般递推用的种子。共同 Gamma 因子的欧拉常数抵消，故 \([b^k]K_{ij}\) 的权不超过 \(4+k\)。

## 4　相邻角幂只需六个矩

把两个上参数暂记 a、d，令 \(G={}_2F_1(a,d;c;x)\)。把上节 Y 的末因子改成 \((G,\theta G)^T\)，新列记 W。
写 \(\theta W=(M+xD/(1-x))W\)，其中
\[
 M=b A_f\otimes{\bf 1}_2+{\bf1}_3\otimes\begin{pmatrix}0&1\\0&-b\end{pmatrix},\quad
 D=b B_f\otimes{\bf 1}_2+{\bf1}_3\otimes\begin{pmatrix}0&0\\ad&a+d-b\end{pmatrix}.
\]
这里 \(A_f,B_f\) 是 A、B 中的三阶矩阵。对 \(x(1-x) W\) 积分求导，得到
\[
 U_1=(2{\bf1}+M-D)^{-1}({\bf1}+M)U_0,
 \qquad U_n=\int_0^1x^n W\,dx .
\]
所有移位都从 \(a=d=-3b\) 向下走，故两端边界项为零。左矩阵的特征值是 \(2-b-a,2-b-d\)，均在原点可逆。Gauss 相邻关系可用幂级数逐项检验，记 \(G_-={}_2F_1(a-1,d;c;x)\)，有
\[
 (c-a)\binom{G_-}{\theta G_-}
 =\left[\begin{pmatrix}c-a&1\\0&1-a\end{pmatrix}
 -x\binom{1}{1-a}\begin{pmatrix}d&1\end{pmatrix}\right]
 \binom{G}{\theta G}.
\]
把右边的两个矩阵分别作用到 \(U_0,U_1\) 的每对分量即可。下降 d 只须交换 a 与 d。程序用 \((d,1)\) 是相应二阶块的左本征行这一事实，把逆运算化成三步上三角递推。

## 5　半径与独立检查

在 \(b=0\)，\(f=1\)。对 \(g_{ij}\) 的终止多项式逐项积分得到
\[
 I_{ij}(0)={}_2F_1(-1-i,-1-j;2;1)=\frac{(N+3)!}{(i+2)!(j+2)!}.
\]
于是 (3) 剥去颜色比后，最高极点系数及母函数恰为
\[
 h_N=\frac{16\,2^N(N+1)}{(N+2)(N+3)},\qquad
 \sum_{N\ge0}h_N z^N=
 16\,\frac{(t-2)\log(1-t)-2t}{t^3},\qquad t=2z .
\]
这里母函数没有乘公共的 \(z^{-1+3b}\)。它的半径恰是 \(1/2\)。其它固定 Laurent 阶至少有这个半径。证明可取 \(|b|=\delta<1/16\)。在 \(0\le x\le1\) 对高斯级数用 Cauchy–Schwarz。不等式 \(|(1+b)_m|\ge(1-\delta)_m\) 给
\[
 |{}_2F_1(a,d;1+b;x)|^2\le
 {}_2F_1(a,\bar a;1-\delta;1)\,{}_2F_1(d,\bar d;1-\delta;1).
\]
Gauss 求和和 Gamma 比的渐近式给右侧 \(4^{i+j}\) 乘一个固定多项式的上界。函数 f 在同一圆周上一致有界，\(x^{-\delta}\) 可积。(1) 与 (3) 合并后，Gamma 比同 \(b=0\) 的比值也至多按多项式增长。对于 \(b=0\)，二项式乘 Gamma 比以后只剩固定个 i、j、N 的一次因子之比。对 b 使用 Cauchy 估计即得结论。全切口在正角处解析，因此不能把这个中间分项位于 \(z=1/2\) 的奇点解释成完整谱的奇点。

[六矩结果](../results/v20rfbox6.json)给出 \(0\le N\le128\) 的 \(b^{-4}\) 至 \(b^1\)。前四阶的 \(b^{-4}\) 至 \(b^0\) 已与 [七轴 0 至 2 阶](../results/v20rfcycleall_three.json) 和[第 3 阶](../results/v20rfbox_D3.json)逐项核对。前两阶另与原分区计算比到 \(b^1\)。六个矩不使用七轴结果作边界。

~~~powershell
python src/v20rfbox6.py 128 1
python tests/v20rfbox6_check.py
python tests/v20rfbox6_check.py --rays
~~~

最后一条会从矩形有理式重新执行前四阶的七轴推前。将最大阶数改成 L 时，六矩法的有理运算次数是 \(O(L^2)\)，相邻两层占 \(O(L)\) 个定阶 Laurent 向量。这里不把大整数的位数当作常数来估算墙钟时间。
