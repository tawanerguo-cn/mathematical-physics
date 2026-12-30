# RV 的 \(E\ni7\) 五边形在次领幂的收缩 1 和 2

[结果表](../results/v20rfourp_sum.json) 给出 \(N=(0,1,3,7,15)\) 在 \(E\ni7\) 时的两种三角收缩，包含由最大切割分部产生的逆 Gram 项。沿用 [单圈五边形](v20jpent.md) 的 \(b=-\epsilon\) 与 Born 归一化，已剥去 \(a^3\,dz\,z^{3b}\)，未乘 16。表内按 FFF、FFA、FAA、FAf 分色，保留 \(b^{-6}\) 到 \(b^0\)。总装只读一次 `terms`，未列出的幂次为零。`by_cut` 分开两个收缩，`by_chart` 再按条件球坐标图拆开。收缩 0、3、4 和无 7 的余项另计。

四个颜色在 \(b^{-6},b^{-5}\) 的和均为零。各色数值供总装核对，计算与保存均使用精确系数，最高权为 5。

| 颜色 | \(b^{-4}\) | \(b^{-3}\) | \(b^{-2}\) | \(b^{-1}\) | \(b^0\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| FFF | \(89/280\) | −6.2432589901 | 71.208582302 | −568.84138857 | 3859.48782709 |
| FFA | \(293/840\) | −5.0343556585 | 43.611582624 | −309.66437599 | 1968.35132397 |
| FAA | \(-3271/40320\) | 1.4854132857 | −14.806699642 | 109.99485072 | −714.96665385 |
| FAf | \(1/72\) | −0.3962961941 | 4.4884673856 | −32.848435269 | 199.63167572 |

## 测量与条件球坐标

[分子源](../src/v20rmv_cut.py) 在 \(p=s_{01},q=s_{02},f=s_{12},p+q+f=1,\ x+y+r=1\) 下给出正式权。对探测对 \(a_0a_1\)，它已经包括次领幂造成的一份 \(x_{a_0}x_{a_1}/s_{a_0a_1}\) 位移。仍需乘原测量的
\((x_{a_0}x_{a_1})^{1+3b}s_{a_0a_1}^{-3b}(-D)^{b-1/2}\)，其中
\(D=(fx-pr-qy)^2-4pqry\)。输入探测器序号依次为 \(12,02,01\)。

[坐标变换](../src/v20rfourp_data.py) 在收缩 2 上先反转 \(p\leftrightarrow f,\ x\leftrightarrow r\)，收缩 1 保持原序。若 \(q,f\) 的整数幂同时为负，反复乘 \(1=(q+f)/(1-p)\) 拆开，直至至少一项非负。若 \(q\) 仍为负，则交换 \(q\leftrightarrow f,\ x\leftrightarrow y\)，连同探测对一起交换。最终图号 \(j=0,1,2\) 对应当前标号中的 \(01,02,12\)。

令 \(t=1-p,\ U=1-tu,\ \omega=U/(1-t)\)，取
\[
r=\frac{t(1-u)}{U},\qquad x=\frac{(1-t)w}{U},\quad
y=\frac{(1-t)(1-w)}{U},\qquad f=tz,\quad q=t(1-z).
\]
特别是 \(1-r=(1-t)/U\)，其整数幂会同时平移 \(1-t\) 和 \(U\) 的幂次。令
\[
m=u+w-2uw,\quad d^2=4u(1-u)w(1-w),\quad z=m+d h,\qquad
D=-[t(1-t)/U]^2d^2(1-h^2).
\]
测度 \(dx\,dr\,dp\,df/\sqrt{-D}\) 变为
\(t(1-t)U^{-2}dt\,du\,dw\,dh/\sqrt{1-h^2}\)。
每份 \(1/D\) 因而给出系数 \(-1/4\) 及相应幂次位移。

用 \(dh\,(1-h^2)^{b-1/2}/B(1/2,b+1/2)\) 在 \([-1,1]\) 归一平均，记
\[
a=-3b\,{\bf1}_{j=2},\quad c=-3b\,{\bf1}_{j=1},\quad
M_n=\langle z^{n+a}(1-z)^c\rangle,\qquad
Z=\langle z^a(1-z)^{c-1}\rangle.
\]
三分量基底为 \(M_0,(u-w)M_{-1},(1-u-w)Z\)。分部
\(\partial_z\{[d^2-(z-m)^2]^{b+1/2}z^{a+n}(1-z)^c\}\) 并用
\(z^n/(1-z)=1/(1-z)+\sum_{k=n}^{-1}z^k\) 得到 \(n<0\) 时
\[
\begin{aligned}
(a+n)(u-w)^2 M_{n-1}
={}&[(1+2b+2a+2n+2c)m-c]M_n\\
&+c(1-u-w)^2\left[Z+\sum_{k=n}^{-1}M_k\right]
-(1+2b+a+n+c)M_{n+1}.
\end{aligned}
\]
若 \(I_n\) 比 \(M_n\) 再多 \(1/(1-h^2)\)，则
\((u-w)^2I_{n-1}=2m I_n-I_{n+1}-d^2M_{n-1}\)。
这两式把原有递推延长到本次出现的 \(f^{-3}\)。非负 \(q\) 次幂直接展开 \((1-z)^q\)。

## 两个三角的参数积分

[移位和分部程序](../src/v20rfourp_basis.py) 使用
\(\Gamma(A-b)F_\alpha^{b-A}\alpha^\nu\Lambda^{-1-\eta}\)。
收缩 1 取 \(\alpha_0=1-s,\alpha_2=s\lambda,\alpha_3=s(1-\lambda)\)，此时
\(F_\alpha=s(1-s)(1-t\lambda),\ \Lambda=1-s(1-r\lambda)\)。
设 \(\nu=(n,l,k), L=2+l+k-A,\ H=n-A\)。先积 \(s\) 给出
\[
\Gamma(A-b) B(L+b,1+H+b)
\int_0^1 \lambda^l(1-\lambda)^k(1-t\lambda)^{b-A}
 {}_2F_1(1+\eta,L+b;1+L+H+2b;1-r\lambda)\,d\lambda .
\]
\(A=2\) 的 Gram 项沿用原有分部。\(A=1,H=-1\) 用
\({}_2F_1(1,1+b;1+2b;1-z)=(2-F_*(z))/z\) 起步，其中 \(F_*(z)={}_2F_1(1,b;1+2b;1-z)\)。
对 \(A\le0\)，把上式首参数为 1 的超几何函数记为 \(F_{L,H}(z)\)，这里 \(z=r\lambda\)。
由 Euler 权上分别插入 \(s\) 和 \(1-s\)，得到
\[
 F_{L+1,H}=\frac{(1+2b+L+H)(F_{L,H}-1)}{(b+L)(1-z)},\qquad
 F_{L,H+1}=\frac{(1+2b+L+H)(1-z F_{L,H})}{(1+b+H)(1-z)}.
\]
从 \(F_{0,0}=F_*\) 出发，首参数从 \(e\) 提至 \(e+1\) 时作用 \(1-(1-z)\partial_z/e\)，代入
\(z(1-z)F_*'=b[(1+z)F_*-2]\)。实际输入若生成 \(\lambda^{-1}\)，其系数均满足 \(2P+Q=0\)，即只出现 \(P(F_*-2)\)，程序逐项检查。

收缩 2 取 \(s=\alpha_0+\alpha_1,\lambda=\alpha_1/s\)，按反转后的变量记，得到
\[
\Gamma(A-b)B(2+n+l-A-(1+\eta)+b,1+k-A+b)
\int_0^1 \lambda^l(1-\lambda)^n(1-t\lambda)^{b-A}
 (1-r\lambda)^{-1-\eta}\,d\lambda .
\]

两者使用同一列向量 \(g=(1-t\lambda)^b (F_*(r\lambda),1)^T\)，满足
\[
g'=b\left(\frac{C}{\lambda}+\frac{D_r}{\lambda-1/r}
+\frac{\mathbf 1}{\lambda-1/t}\right)g,\qquad
C=\begin{pmatrix}1&-2\\0&0\end{pmatrix},\quad
D_r=\begin{pmatrix}-2&2\\0&0\end{pmatrix}.
\]
记 \(J(n,A,k)=\int_0^1\lambda^n(1-t\lambda)^{-A}(1-r\lambda)^{-k}g\,d\lambda\)，
\(C_w=b\int_0^1 Cg\,d\lambda/\lambda\)。
对 \(g/(1-r\lambda)^m\) 求导积分，可递推任意高阶 \(r\) 处的极点
\[
r(m\mathbf1-bD_r)J(0,0,m+1)
=\frac{g(1)}{(1-r)^m}-g(0)-C_w
-br C\sum_{h=1}^mJ(0,0,h)+btJ(0,1,m).
\]
其余整幂用二根部分分式和多项式移位消去。所有积分保留解析延拓，先在相应端点可积分的参数域分部，再对移位参数延拓。

## 阶数与复现

[三次积分](../src/v20rfourp_run.py) 按 \(w,u,t\) 的次序调用已有的移动极点 Euler 递推。先把有理权整体乘 \(b^3\)，逐项验证最低阶非负。三次简单极点积分各取一份 \(b\)，故最后须除 \(b^6\)。中间有理级数保留到 \(b^7\)，[汇总](../src/v20rfourp_sum.py) 只用到 \(b^6\)，由 [固定端点矩](../src/v20jric_exact.py) 和正则 Gamma 展开逐阶卷积。所有 \(1-2u\) 表观分母都经多项式除法检验余式为零。

[换元核验](../results/v20rfourp_map.json) 在
\((b,t,u,w,z)=(17/79,7/13,2/7,3/11,4/9)\)
对所有 53,089 个原始项用有理数重新代入。给三种探测权各加一个不同的整数标记，在两张互反图上同时取值，按收缩、颜色、\(\nu,\eta,A,g\) 分开比较。170 组逐项对上 [合并输入](../results/v20rfourp_input.jsonl.gz) 的 44,538 条记录。

[直接求积与回归](../results/v20rfourp_check.json) 对全部 49 种三角参数和 86 种球面权各取两个内点。三角在 \(b=3/5\) 上把 \(\lambda\) 换成五次幂，再直接对原超几何表示作 97 点 Gauss 积分。球面在 \(b=3/2\) 上直接积 \(h\)，两个内点分处 \(u-w\) 与 \(1-u-w\) 变号前后。以 \(\max(1,|x|,|y|)\) 作分母，77 位精度下最大偏差分别为 \(1.68\times10^{-64}\)、\(4.29\times10^{-74}\)。另把领幂 FFF、\(E=(3,7)\) 两种收缩的原始权送入次领幂程序，\(b^{-6}\) 到 \(b^0\) 的 14 个系数均与旧结果符号相等。

另一条独立角积分先做整个球面卷积，再处理 \(u,t\)。依 [球面拉普拉斯递推](../src/v20jpent_alltwo.py) 取 \(Y_n\) 为 \(z^{a+n}\) 的球面积分，并同时积掉带权的 \(w\)。图号 1 先交换 \(z,w\)。收缩 1 的 \((\omega-w)^v\) 直接展开为多项式。由
\[
 u(1-u)Y_n''+(1+b)(1-2u)Y_n'
 =(a+n)(a+n+b)Y_{n-1}-(a+n)(a+n+1+2b)Y_n
\]
和 \(w\) 分部关系移去整数幂，得到维数 3 或 4 的矩系统。这条路径只需剩下的 \(u,t\) 两个原函数，不用条件球坐标法的固定端点矩。它和主算法共用测量换元与三角移位。[收缩 1](../results/v20rfourp_spinone.json) 和 [收缩 2](../results/v20rfourp_spin.json) 的比较按每色每图独立进行，24 张图的 168 个 Laurent 系数全部符号相等。

在项目的 Python 环境中按以下次序从项目根目录运行。已有的 24 个图文件会被复用，需从头复算时可在独立副本中只保留输入和公共端点矩。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
python src/v20rfourp_data.py
python src/v20rfourp_run.py
python src/v20rfourp_sum.py
python tests/v20rfourp_check.py
python tests/v20rfourp_map.py
python tests/v20rfourp_spin.py
python tests/v20rfourp_spinone.py
```
