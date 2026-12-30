# 裸 RV 的 11 分支，双质量三角在 \(z^0\) 的系数

取 \(b=-\epsilon,\ h=1+b\)，归一化同 [RV 领先项](v20rvjet.md)。[系数表](../results/v20r11tri_sum.json) 只包含 \(N=(0,1,7),(0,3,7),(0,1,7,15),(0,3,7,15)\) 四条链。每行 terms 为 \([c,0,0,k,C]\)，表示色 \(c\) 中 \(z^{3b} b^k C\,dz\) 的贡献。公共 \(z^{3b}\) 尚未展开，零项略去。这里沿用 Born 归一化的 \((\alpha_s/(2\pi))^3\) 裸切，未加 UV 反项及其它区域。

四条链合并后共有 26 个非零项。下表给出各色首项与常数项，完整的精确表达式在系数表中。所有颜色的 \(b^{-6}\)、\(b^{-5}\) 均为零。

| 颜色 | 首个非零幂 | 首项系数 | \(b^0\) 近似值 |
|---|---:|---|---:|
| FFF | −4 | \(-7/6\) | −794.3925093093 |
| FFA | −4 | \(-329/240\) | −1651.406693412 |
| FAA | −4 | \(-41/960\) | 187.7850175286 |
| FFf | −3 | \(2\pi^2/3-5079/700\) | 289.9638136716 |
| FAf | −3 | \(5\pi^2/12-30697/7200\) | 69.35284562970 |
| S | −2 | \(\pi^2/12-\zeta(3)/2-38437/172800\) | −0.09265003666012 |

## 按每个探测对平移幂次

[标量源](../src/v20rmv_scalar.py) 在这四条链上有 51,348 条记录，其中 11,546 条为 \(r_{\rm ord}=0\)。[输入程序](../src/v20r11tri_data.py) 对 \(r_{\rm ord}=1\) 的行直接选择三个探测对，对 \(r_{\rm ord}=0\) 的行先按同一个探测对应用 measure。分子已带 \(D_{\rm CDR}=4+2b\) 的多项式和硬圈参数的阶乘。

令 \(\sigma_{ij}=s_{ij}/z'\)，\(D_{ij}=\sigma_{ij}/(x_i x_j)\)，以 01 对为参考尺度。次领先项的径向积分满足
\[
 \int dz'\,(z')^{3b}\delta(z-z'D_{ij})
 =z^{3b}D_{ij}^{-3b}\frac{x_i x_j}{\sigma_{ij}} .
\]
因此每一对先把 \(\sigma_{ij}\) 的幂减一，\(x_i,x_j\) 的幂各加一。此时 \(\sum m_\ell-k-A=-2\)，可以直接复用领先角核，原有的探测能量权 \(x_i x_j\) 仍保留。若直接在次领先分子上只乘 \(D_{ij}^{-3b}\)，便少了这次平移。能量满足 \(x+y+r=1\)，measure 中 \((-6-8b)\sum\sigma\) 的分母 \(x+y+r\) 在这一规范下为一。

017 类反向标记参数并互换粒子 0 与 2。令 \(F=\sum\sigma_{ij}\)，
\[
 t=1-\frac{\sigma_{01}}{F},\qquad
 x=\frac{(1-t)w}{1-tu},\quad y=\frac{(1-t)(1-w)}{1-tu},\quad
 r=\frac{t(1-u)}{1-tu}.
\]
于是 \(\sigma_{12}/F=t\zeta\)，\(\sigma_{02}/F=t(1-\zeta)\)。若 \(x,y\) 交换，探测编号 1、2 也要交换。角偏分式按 \(1=\zeta+(1-\zeta)\) 分拆，同时保留共同径向幂 \(t^{m_{02}+m_{12}}\)。结果里的 charts 对应这一步完成后的坐标编号。

## 扩展双质量圈核

写 \((\alpha_0,\alpha_1,\alpha_2)=(1-s,s\lambda,s(1-\lambda))\)。圈的软二次型是 \(F s(1-s)(1-t\lambda)\)。令
\[
 c=1+\nu_0-A,\quad l=1+\nu_1,\quad m=1+\nu_2,\quad
 d=l+m-A,\quad v=|J|+\sum\eta .
\]
若无 J，或有 J 且原链是 017 型，令 \(d'=d-v\)，硬分母为 \([s(1-r\lambda)]^v\)。037 型有 J 时，硬分母为 \([1-s(1-r\lambda)]^v\)，取 \(d'=d\)。积掉 s 得到
\[
 \Gamma(A-b)B(c+b,d'+b)
 \int_0^1 d\lambda\,
 \lambda^{l-1}(1-\lambda)^{m-1}(1-t\lambda)^{b-A}\,H_v(r\lambda),
\]
另有共用的 \(F^{b-A}\)。无 J 时 \(H_0=1\)，017 型取 \(H_v(z)=(1-z)^{-v}\)，037 型取 \(H_v(z)={}_2F_1(v,d+b;c+d+2b;1-z)\)。

[圈递推](../src/v20r11tri_loop.py) 将 037 型归到 \(H(z)={}_2F_1(1,b;1+2b;1-z)\) 和 1。对 \(v=1\) 先看 Beta 权的平均 \(H_{d,c}\)。它满足
\[
 H_{0,1}=H,\qquad H_{1,0}=(2-H)/z,\qquad
 H_{d+1,c}=\frac{d+c+2b}{d+b}\frac{H_{d,c}-1}{1-z},
 \qquad
 H_{d,c+1}=\frac{d+c+2b}{c+b}\frac{1-zH_{d,c}}{1-z}.
\]
再用 \(H_{v+1}=(1+(z-1)\partial_z/v)H_v\) 处理 \(v=2,3\)。

记 \(g=(1-t\lambda)^b (H(r\lambda),1)^T\)，
\[
 g'=b\left(\frac{C_0}{\lambda}+\frac I{\lambda-1/t}
                   +\frac{D_0}{\lambda-1/r}\right)g,\quad
 C_0=\begin{pmatrix}1&-2\\0&0\end{pmatrix},\quad
 D_0=\begin{pmatrix}-2&2\\0&0\end{pmatrix}.
\]
于是只需
\(
 J_{n,A,k}=\int_0^1\lambda^n(1-t\lambda)^{-A}(1-r\lambda)^{-k}g\,d\lambda .
\)
当 \(n<-1\) 时对 \(\lambda^{n+1}g\) 分部，得
\[
 ((n+1)I+bC_0)J_{n,0,0}
 =g(1)-g^{\rm reg}_{-1-n}+btJ_{n+1,1,0}+brD_0J_{n+1,0,1}.
\]
\(g^{\rm reg}_k\) 是原点指数零支的 Taylor 系数，漏掉它会改变有限项。对 \(n=-1\)，已有六维基给出 \(H-2\) 组合。把未定标量有限部作为第七个形式分量，81 组物理系数中它都严格为零。对于 \(k\ge3\)，对 \((1-r\lambda)^{1-k}g\) 分部，得到
\[
 r((k-1)I-bD_0)J_{0,0,k}
 =(1-r)^{1-k}g(1)-g(0)-bC_0J_{-1,0,k-1}+btJ_{0,1,k-1}.
\]
其余幂次通过偏分式和移位归回 [已有基](../src/v20rvjet_lambda.py)。


## 条件角矩和三次 Euler 积分

[角矩程序](../src/v20r11tri.py) 只需在领先结果上增补 \(\zeta^{-3}\) 和 \((1-\zeta)^{-1}\) 的若干矩。设 \(M_n=\langle\zeta^{a+n}(1-\zeta)^c\rangle\)，其中 \(a=-3b\,\mathbf 1_{j=2}\)，\(c=-3b\,\mathbf 1_{j=1}\)，并设
\[
 d=u+w-2uw,\quad d_0=u-w,\quad d_1=1-u-w,\qquad
 R_n=\langle\zeta^{a+n}(1-\zeta)^{c-1}\rangle.
\]
对球面余弦的分部积分给出
\[
\begin{aligned}
 (a+n)d_0^2 M_{n-1}
   &=\big[(1+2b+2a+2n+2c)d-c\big] M_n \\
   &\quad -(1+2b+a+n+c) M_{n+1}+c d_1^2R_n .
\end{aligned}
\]
对负整数 \(n\) 有 \(R_n=R_0+\sum_{i=n}^{-1}M_i\)。取 \(n=-2\) 求出 \(M_{-3}\)。若外分母指定的能量取向不允许互换 \(x,y\)，且还出现 \((1-\zeta)^{-1}\)，则相应测量必为 \(j=1\)，已有角基正好含 \(d_1R_0\)。

接着沿用 [条件角的移动极点](../src/v20rvjet_ix.py)，在 \(w,u,t\) 上依次积分。对 \(u\) 部分分式的每个主部先将余下因子 \(t,1-t,1-2t\) 通分，再聚合各单项。[第二轴](../src/v20r11tri_stage.py)和[末轴](../src/v20r11tri_last.py)按分子所在的行递推，避免构造整个逆矩阵。若 \(X(b)\) 是当前分子行，\(W\) 是本步的留数，\(m\ne0\) 为偏离单极的整数，分部系数为
\[
 -bX(b)(mI+bW)^{-1}
 =-\frac{b}{m}X(b)\sum_{j\ge0}(-bW/m)^j .
\]
只需余下精度内的非零项。最初的有理权乘 \(b^3\) 存储，三层 Euler 单极积分各按 \(b\,d\log\) 归一化，故归档行和周期表的乘积需除以 \(b^6\)。

[末轴有理行](../results/v20r11tri_rows.json.gz) 按颜色和测量分组，每个分组都已把四条圈链相加。全部非零行的 \(b\) 次数至少是一，常数提取只用到 [原有周期表](../src/v20rvjet_ifinal.py) 的权重五。除有理移位及 \(1/(2h)\) 外，共同因子为
\[
 e^{-3\gamma_E b}
 \frac{\Gamma(1-b)^2\Gamma(1+b)}
 {\Gamma(1+2b)^2\Gamma(1-2b)} .
\]
[收缩程序](../src/v20r11tri_sum.py) 在有理数上将周期按单项式分解，最后乘这一个共同因子。三个测量的贡献分别保存在 charts，最终的 terms 不重复包含这些分量。

## 检查与复现

- [圈参数核验](../results/v20r11tri_loop_check.json) 对全部 81 个 \((N,A,\nu,\eta)\) 组合，在 \(b=1/3\) 以 \(\lambda=s^3\) 作 Gauss 积分，将原始超几何函数与六维基表示相比较。两组测试的最大相对差为 \(9.09\times10^{-21}\) 和 \(1.67\times10^{-36}\)。
- [角矩核验](../results/v20r11tri_angle_check.json) 对全部 77 个 \((j,m_{02},m_{12})\) 组合，在 \(b=1/5\) 用三个内点的 132 点 Gauss–Jacobi 球面求积。最大相对差为 \(9.72\times10^{-13}\)。这些数值是局部一致性检查。
- [领先项回归](../results/v20r11tri_lp_check.json) 比对全部 11,546 条领先标量记录，系数在 \(D_{\rm CDR}=4+2b\) 下逐一相同。另对 FFF 颜色的 0 号测量重新约化，与旧表的 187 个非零有理行完全一致。程序还用单态色的 1 号测量检查过两套末轴递推的 481 个非零行。

在项目目录中以 Python 3.12 复算。以下入口直接读取正式行表和周期表，能独立生成颜色总和。

```powershell
$env:PYTHONUTF8="1"
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
python src/v20r11tri_sum.py
python tests/v20r11tri_check.py
```

若要从标量源重建有理行，按下列顺序执行。每个颜色的每个坐标分组都会写独立检查点。颜色文件名前有编号，避免 Windows 将 FFF 和 FFf 视为同名。最后的 `--pack` 会重建正式行表并收缩。每次只启动一个 Python 进程。

```powershell
python src/v20r11tri_data.py
python src/v20r11tri.py
python tests/v20r11tri_loop_check.py
python tests/v20r11tri_angle_check.py
python tests/v20r11tri_lp_check.py
foreach ($color in @("S","FFf","FAf","FFF","FFA","FAA")) {
    foreach ($j in 0,1,2) {
        python src/v20r11tri.py $color $j
        if ($LASTEXITCODE -ne 0) { throw "failed $color $j" }
    }
}
python src/v20r11tri_sum.py --pack
```

