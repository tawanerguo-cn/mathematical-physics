# 五体实图中的固定逆序对

[旋量核](../src/v20mixspin.hpp)沿用 [Abelian 核](v20purespin.md)的四维极化和矢量流约定。三条胶子中选 0 为无色插入，另两条为 \(i=1,j=2\)。每个 \({\cal A}_{ij}\) 包含 \(i\) 在 \(j\) 之前的三种排列。
\[
 N=(AB)^2\,\rho_0\sqrt{\rho_i\rho_j}\,s_{ij}
       \frac{-3}{192}\Re\sum_{\rm spin}{\cal A}_{ij}{\cal A}_{ji}^*,
 \qquad \rho_i=u_i v_i .
\]
函数返回 \(N\)，未除以总质量平方 \(H\) 的三次方。去掉 \((AB)^2\rho_0\sqrt{\rho_i\rho_j}\,s_{ij}\) 后，对三种无色腿选择取平均给出原始 \(C_F^2 C_A\) 迹。这里使用四维树，未引入实虚图和虚图。

## 用方向极限消去 \(s_{ij}\) 分母

记 \(a_i=\sqrt{u_i}\)，\(b_i=e^{i\phi_i}\sqrt{v_i}\)，\(\lambda_i=(a_i,b_i)^t\)，\(p_i=\lambda_i\lambda_i^\dagger\)。定义
\[
 \Delta=a_i b_j-a_j b_i,\quad s_{ij}=|\Delta|^2,\qquad
 [X,Y]=X_{11}Y_{22}+X_{22}Y_{11}-X_{12}Y_{21}-X_{21}Y_{12}.
\]
有序流相加后，含 0 的非 Abelian 顶点消失。对 \(i\) 用夸克参考方向，对 \(j\) 用反夸克参考方向。把 \(\sqrt{v_i/2}\)、\(\sqrt{u_j/2}\) 分别吸收入两条极化，
\[
 E_i^+=e_1\lambda_i^\dagger,\quad E_i^-=-\lambda_i e_1^\dagger,\qquad
 E_j^+=-e^{i\phi_j}e_2\lambda_j^\dagger,\quad E_j^-=e^{-i\phi_j}\lambda_j e_2^\dagger.
\]
交换 \(i,j\) 时参考方向也交换。还原归一化后，这一变化只添纵向动量项。0 的两种极化同 Abelian 核。

把每一有序流乘以其自身的旋量差，反序乘 \(-\Delta\)。三胶子合流分子含 \((p_i-p_j)/2\)，利用 Ward 恒等式减去与 \(p_i+p_j\) 成正比的项得
\[
 P=\frac{(u_j+v_j)p_i-(u_i+v_i)p_j}{(u_i+v_i+u_j+v_j)\bar\Delta},
 \quad
 G=-[E_i,E_j]P-\frac{[E_i,p_j]}{\bar\Delta}E_j+
                       \frac{[E_j,p_i]}{\bar\Delta}E_i .
\]
设 \(r=\Delta/\bar\Delta,\ g=a_i b_j+a_j b_i\)。把所有差商在求值前消去，
\[
 P=\frac{1}{u_i+v_i+u_j+v_j}
 \begin{pmatrix}
 (g+r\bar g)/2&r\bar b_i\bar b_j-a_i a_j\\
 b_i b_j-r a_i a_j&-(g+r\bar g)/2
 \end{pmatrix},
\]
\[
 \frac{[E_i^\pm,p_j]}{\bar\Delta}=(b_j,-r\bar b_j),\qquad
 \frac{[E_j^\pm,p_i]}{\bar\Delta}=a_i(-e^{i\phi_j},r e^{-i\phi_j}).
\]
\(r\) 可先把实部和虚部除以两者模的较大值再计算。靠近共线边界时，以调用方给出的稳定 \(\Delta\) 为准。恰在边界时需保留 \(r\)，接口 `tree_limit` 取 \(\Delta=0\)，最后两个参数仅指定一个非零靠近方向。若仅把两条方向相减，舍入至同一方向后无法恢复 \(r\)。

## 递推和归一

用 [Abelian 核的式 (1)](v20purespin.md) 中的 \(M,D,L_\varnothing,R_\varnothing\)。简写 \(L_{0i},R_{j0}\) 为两种无色插入顺序之和，保留有色对先后。此时
\[
 \begin{aligned}
 L_{ij}&=(\Delta L_i E_j+L_\varnothing G)M_{a,ij}/D_{a,ij},\\
 R_{ij}&=-M_{b,ij}(\Delta E_i R_j+G R_\varnothing)/D_{b,ij},\\
 L_{0ij}&=(L_{ij}E_0+\Delta L_{0i}E_j+L_0 G)M_{a,0ij}/D_{a,0ij},\\
 R_{ij0}&=-M_{b,0ij}(E_0R_{ij}+\Delta E_i R_{j0}+G R_0)/D_{b,0ij}.
 \end{aligned}
\]
于是总流为
\[
 T=L_{0ij}\otimes R_\varnothing+L_\varnothing\otimes R_{ij0}
   +L_{ij}\otimes R_0+L_0\otimes R_{ij}
   +\Delta(L_i\otimes R_{j0}+L_{0i}\otimes R_j).
\]
记 \(Z=\sum_k a_k b_k,\ U=\sum_k u_k,\ V=\sum_k v_k\)。
用 \(t=T_{11}/(B+V)\) 或 \(T_{22}/(A+U)\)，两种取法对横向收缩等价，数值上选分母较大的一个。令 \(X=T_{12}+Zt,\ Y=T_{21}+\bar Zt\)，则
\[
 N=\frac{AB}{2}\sum_{\lambda}\Re
       (X_{ij}\bar X_{ji}+Y_{ij}\bar Y_{ji}+2H t_{ij}\bar t_{ji}).
\]
正号来自 \(\Delta\,\overline{(-\Delta)}=-s_{ij}\) 与逆序对的负色系数。

## 核验

[测试](../tests/v20mixspin_check.py)用 GMP 有理数重算 74 个相空间点。26 个点另用[归档迹](../src/pure5_archive.py)的 \((P_{ij0}+P_{ji0}-Q_0)/16\) 逐个精确核对，并在完整排列点核对三种选择的平均。12 个随机点用 [Berends–Giele 递推](../src/pure5_bg.py) 独立算色序 Gram 矩阵。详见[结果](../results/v20mixspin.json)。

稳定传入 \(\Delta\) 时，相对有理数结果的最大相对误差为双精度 \(1.10\times10^{-15}\)、长双精度 \(3.76\times10^{-19}\)。极近共线的 5 个样本由双精度输入直接相减得到零，表中写为 null。随机对数均匀压力测试 16000 点，双精度和长双精度之差除以 \(ABH^2\) 后最大为 \(4.74\times10^{-14}\)，近零干涉项的相对差最大为 \(5.45\times10^{-8}\)。当次单线程实测双精度约 2.37 微秒每点。复现命令为 `python tests/v20mixspin_check.py`。
