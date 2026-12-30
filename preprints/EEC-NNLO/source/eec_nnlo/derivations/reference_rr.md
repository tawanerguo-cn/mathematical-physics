# 五体矢量 singlet 的加速核与平滑投影

这里仅计算 [singlet_eik.md](singlet_eik.md) 全局软映射中的 \(q\bar q Q\bar Q g\) 实五体减局域软反项，剥离 \(\kappa\)。尚需合并同一映射下的四体 RV 与积分反项。采用保持探测器对的另一种映射时，各部分的有限值不能直接混用。复用的是电流、颜色投影、全局映射和相空间参数化。以下用两条闭合 Dirac 迹独立实现自旋和。

## 迹与内核

`src/reference_rr_gen.py` 为 \(J_{1;1}J_{2;2}^*\) 枚举 \(6^2\) 种排序，为 \(J_{1;2}J_{2;1}^*\) 枚举 \(4^2\) 种排序。对两条夸克线分别置入外腿自旋和，第二个电流上的顶点及传播子倒序，得到两条各长 8 的普通 Dirac 迹。传播子动量以末态动量子集或该子集的负表示，光子入射动量等于全体末态之和。把每条迹以 Clifford 代数化为 \(7!!=105\) 项，选择第一项与第 \(j\) 项配对的符号为 \((-1)^j\)，\(j\) 从 2 开始。跨两迹的内部胶子指标、光子和实胶子指标通过度规消去，每个无剩余向量的闭环给 4。两个外部极化和 \(-g\) 的负号相乘为正。最后剩四对动量，使用 \(s_{ij}=2p_i\cdot p_j\)，两迹首因子与极化和约定给 \(4^2/(8\,2^4)=1/8\)。生成 52 项有理函数和，编译时复用 106 个动量组合点积。该操作只在已指定的四维局域减除差中使用，未省略任何与显式极点相乘的高阶维数项。

`build/reference_rr.so` 可由 `ctypes` 调用。`real`、`real_ld` 接收连续的 `double p[5][4]`，每行先能量后空间分量，最后一行为胶子，返回双精度 \(G_5\)。`real_batch`、`real_batch_ld` 的参数为 `int n, const double *p, double *out`，连续的 \(n\times5\times4\) 输入，输出 \(n\) 个实数。`_ld` 表示内部用 long double。对无质量腿以 \(E_iE_j|\hat n_i-\hat n_j|^2\) 稳定地求 \(s_{ij}\)。`real_s` 可直接给十个不变量，顺序为 12、13、14、15、23、24、25、34、35、45。以上均不含颜色、相空间、对权或软减除。

`results/reference_rr_checks.json` 的 24 个点与独立开线旋量实现比较，用 \(|a-b|/(1+|b|)\) 度量，五体核最大差 \(7.5\times10^{-12}\)，加权减除差最大 \(1.7\times10^{-12}\)，两条线互换、各自夸克与反夸克交换后最大差 \(3.5\times10^{-16}\)。三条路径上 \(G_5/(\mathcal S G_s)-1\) 随 \(x\) 一次减小。批量调用的初测均摊每点约 1.65 微秒，内部用 long double 约 5.29 微秒，取决于 CPU 负载。

## 取样与观测量

沿用 `src/singlet_eik_rr.py` 的质量变量 \(a=\sqrt{\tilde s_{12}}, b=\sqrt{\tilde s_{34}}\)。先折叠单位方形到 \(a+b\le1\)，两对的三动量大小为 \(p=\sqrt{[1-(a+b)^2][1-(a-b)^2]}/2\)。两个静止系各向同性衰变，去整体转动后取两极角的 \((1+\cos\theta)/2\) 即 \(r,s\)，并取相对方位 \(\phi/(2\pi)\)。质量变量、二体相空间及折叠合给 \(4abp\)，其积分为 \(1/12\)。随机等概率选一条映射后硬腿 \(i\)，以该腿作极轴，按 \(z_{in}=u^2\) 取胶子方向并随机方位。对所有四个轴的混合概率密度作补偿，乘 \(8/\sum_i z_{in}^{-1/2}\)。胶子能量分数 \(x\) 另换元并乘相应 Jacobian。应用全局映射后
\[
 s_{i5}=x\tilde x_i z_{in},\quad x_i=(1-x)\tilde x_i+s_{i5},\quad
 s_{ij}=(1-x)\tilde s_{ij},\quad
 \mathcal S=-4\mathcal D[s_{ij}/(s_{i5}s_{j5})].
\]
`src/reference_rr_mom.cpp` 实际累加
\[
 \frac{x(1-x)^2}{64}\left[G_5W_5-\mathcal S G_s W_4\right]
\]
乘上述取样因子。包容量用 \(W_n=1\)，等价于完整有序 EEC 的 \(2z\) 矩。其余取 \(W_n[f]=\sum_{i<j}x_ix_j f(z_{ij})/2\)，\(f_C=6z(1-z)\) 及
\[
 f_k(z)=f_C(z)\,9{8\choose k}z^k(1-z)^{8-k},\qquad 0\le k\le 8 .
\]
这是九个平滑线性泛函，不等于九个角点。程序核对逐事件 \(\sum_k W[f_k]/9=W[f_C]\)，包括测量实胶子的四个配对。各投影之间相关，`per_seed` 保存每个独立随机化的 12 维均值，可计算投影间的样本协方差。

## 结果与稳定性

`results/reference_rr_main.json` 是长双精度正式样本。`stages[-1]` 给最后一轮 16 个独立 scramble 的均值与跨 scramble 标准误，每个 262144 次取样。保留所有事件，未裁剪离群点。前缀抽样的各阶段相互相关。`alt` 和 `boundary` 是独立复核。

| 数据文件后缀 | 变量和精度 | 包容 | \(6z(1-z)\) |
|---|---|---:|---:|
| main | \(x=t^2\)，long double | \(-0.19925\pm0.00259\) | \(-0.07195\pm0.00054\) |
| alt | \(x=t^{3/2}\)，double | \(-0.19873\pm0.00277\) | \(-0.07175\pm0.00035\) |
| boundary | \(x=t^2,\ r,s=\sin^2(\pi u/2)\)，long double | \(-0.19901\pm0.00148\) | \(-0.07128\pm0.00047\) |

第二种参数化存在包容量约 \(2.84\times10^4\) 的极端单点。该点在两精度下复算相符，靠近 \(b,r\) 同时很小的边界。第三组另提高 \(r,s\) 两端取样密度，保留精确 Jacobian。首个正式样本块的 32768 个相同点在两种精度下，所有投影均值变化不超过 \(2.5\times10^{-13}\)。这不保证多重未分辨边界的严格方差上界，跨 scramble 标准误只反映实测波动。各组不合并，避免事后按观测误差选权。

## 复算命令

~~~bash
bash src/reference_rr_build.sh
python src/reference_rr_check.py
python src/reference_rr_run.py --power 15 --shifts 8 --out trial
python src/reference_rr_run.py --power 18 --shifts 16 --seed 71129 --variant 0 --ld --out main
python src/reference_rr_run.py --power 19 --shifts 24 --seed 77211 --variant 2 --out alt
python src/reference_rr_run.py --power 18 --shifts 16 --seed 82191 --variant 3 --ld --out boundary
python tests/test_reference_rr.py
~~~

用 g++、Python、NumPy、SciPy。各阶段日志见 `data/reference_rr_*.log`。离线回归只读取原始 JSON，不要求编译器。重建五体核与逐点检查不需要下载外部矩阵元程序。
