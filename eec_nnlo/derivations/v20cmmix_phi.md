# 五体 \(C\) 矩余项的一次精确方位积分

对 [FFA 矩](v20cmmix.md) 的最后八维内部差，可以在每个角点有限代数地积掉 \(\gamma\) 的方位 \(\phi\)，留下七维积分。这里没有用到 \(\nu\) 导数，因为只有四个轴都取差时才出现这个积分。以下给出一条不要求各极点互异的实现。

## 清分母与单位圆变换

令 \(u=e^{i\phi}\)。对固定 \(\alpha,\beta,l,d,r,s,\psi\)，其余量中仅 \(\gamma\) 的相对方位变化。记 \(m_{abc}=s_{ab}+s_{bc}+s_{ca}\)，\(m_{abcd}=\sum_{i<j\in\{a,b,c,d\}}s_{ij}\)。真树连同 \(C\) 测量的公共分母可取为
\[
 \mathcal D(u)=D^3 E_\gamma E_i E_j
   \prod_{q=a,b}\left[m_{q\gamma ij}^2
                           m_{q\gamma i}m_{q\gamma j}\right].
\]
取相干流 \(A_{ij}\) 与逆序 \(A_{ji}\) 的干涉，前者中只有 \(a\gamma i,b\gamma j\) 的三腿传播子，后者中只有 \(a\gamma j,b\gamma i\)，故这四条都只需一次。两条四腿传播子能同时出现在两边，保留平方。余下 \(D^3\) 来自公共质量归一，\(E_\gamma E_i E_j\) 来自测量。\(E_a=A,E_b=B\) 是常数。

每一个因子均为正的一次 Laurent 式 \(P=a+b u+\bar b/u\)。乘积 \(\mathcal D\) 的最高次数为 14，\(F\mathcal D\) 至多 12 次。后一个界也可从[自旋核](../src/v20mixspin.hpp)的无穷远行为读出。

对一般点 \(u\to\infty\)，有 \(D,E_\gamma,E_i,E_j=O(u)\)，而 \(C=O(1)\)，因为 \(s_{\gamma i},s_{\gamma j}\) 的两个能量分母也各随 \(u\) 增长。按自旋核的横向投影，在无穷远用 \(yy\) 给出对角元，\((J_{xx},J_{xy},J_{yx})\) 至多为 \((1,u,1)\) 量级。在 \(u\to0\) 用等价的 \(xx\) 投影则为 \((1,1,1/u)\)。这是将 \(q_0,z_0\propto u\)、共轭量按 \(1/u\) 代入左右两条费米子线得到的次数。故两电流干涉中 \(N=O(u)\)，\(F=O(u^{-2})\)。极限处的退化系数也服从相同的多项式次数界。

将 \(P=d_0|1-z u|^2\)，取
\(d_0=(a+\sqrt{a^2-4|b|^2})/2,\ z=-b/d_0\)。
对 14 个根参数 \(z_i\)，令 \(c=\overline{\sum_i z_i/14}\)，作变换
\[
 u=\frac{\tau+c}{1+\bar c\tau},\qquad
 Z_i=\frac{z_i-\bar c}{1-z_i c},\qquad
 d\arg u=\frac{1-|c|^2}{|1+\bar c\tau|^2}\,d\arg\tau .
\]
于是
\[
 P_\star(\tau)=F(u)\frac{1-|c|^2}{|1+\bar c\tau|^2}
                    \prod_{i=1}^{14}|1-Z_i\tau|^2
\]
是次数至多 13 的 Laurent 多项式。27 个单位根上的值可恢复全部系数 \(p_j\)。当多个极点靠近同一方位时，这个变换也降低了傅里叶和的相消。

## 不拆重根的有限递推

置 \(s_i=\sqrt{1-|Z_i|^2}\) 及
\[
 R(\tau)=\prod_i(1-Z_i\tau)^{-1},\qquad
 f_i(\tau)=\frac{s_i}{1-Z_i\tau}
       \prod_{j<i}\frac{\tau-\bar Z_j}{1-Z_j\tau}.
\]
这是单位圆 \(H^2\) 中的 Takenaka–Malmquist 正交归一系。将 \(R\) 展开成坐标 \(v_i\)，初值 \(A_1=1\)，取
\[
 \begin{aligned}
 D_i(\tau)&=\prod_{j>i}(1-Z_j\tau),\qquad
 a_i=A_i(\bar Z_i)/D_i(\bar Z_i),\\
 v_i&=a_i/s_i,\qquad
 A_{i+1}(\tau)=(A_i(\tau)-a_iD_i(\tau))/(\tau-\bar Z_i).
 \end{aligned}
\]
每步是整除。分母 \(D_i(\bar Z_i)\) 即使有重根也不会为零。由 \(\tau f_j=\bar Z_j f_j+s_j\prod_{k\le j}(\tau-\bar Z_k)/(1-Z_k\tau)\)，投影后的乘法矩阵为
\[
 S_{jj}=\bar Z_j,\qquad
 S_{ij}=s_i s_j\prod_{j<k<i}(-Z_k)\quad(i>j),\qquad S_{ij}=0\quad(i<j).
\]
正交余空间是完整 Blaschke 乘积乘 \(H^2\)，对乘 \(\tau\) 封闭。因此
\(\langle R,\tau^kR\rangle=v^\dagger S^k v\) 对所有 \(k\ge0\) 成立，得到
\[
 \boxed{\int_0^{2\pi} F\,\frac{d\phi}{2\pi}
  = p_0 v^\dagger v+2\Re\sum_{k=1}^{13} p_k v^\dagger S^k v .}
\]

[实现](../src/v20cmmix_phi.py) 的 integral 给出单个角点的精确方位平均，interior 组合全部 16 个角点。[独立检查](../results/v20cmmix_phi_check.json) 比较了 32 组输入，含四条端面各四点。在 1024 点直接平均的对照中，最大缩放差 \(6.64\times10^{-16}\)。去掉圆盘变换时，最差示例的相消指标约 \(10^9\)，缩放差为 \(1.18\times10^{-7}\)。另外四组完整 16 角点差与 512 点直接平均的绝对差均低于 \(4\times10^{-15}\)。

此法给出七维精确表示并用于独立核验。所附 \(C\) 矩生产数值仍采用原八维的方位反射对，每个节点调用自旋核较少。上述样本检查没有为圆盘接近退化的极限提供统一浮点误差界。
