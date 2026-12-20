# 双内快度间隔 12 的横向积分与余项

本节沿用《v20backrad》式 (2)。归档 `results/v20backgap12_partial.json` 保留 \(e^{-2\gamma_E b}\) 并先取 \(\eta\) 常数项，已做旁观腿置换和探测器反射平均。外部相空间因子、Mellin 导数和别的间隔均由总装另加。这里的 \(k=3,2\) 分别对应 LP、NLP。**这份表只给出已解部分，不能直接代入物理对数系数。**

## 两次反射与轨道

取 \(v=(1,r,s)\)，原两条间隔的变量是 \(r,s/r\)，测度为 \(d\log r\,d\log s\)。取横向维数 \(2h=2+2b\)，\(\sum t_i=e\)，\(e^2=1\)。置 \(A_i=t_i^2/v_i,\ B_i=v_i,\ C_{jk}=v_kA_j+v_jA_k-2t_j\cdot t_k\)。编码以 1、2、4 表示三条腿，单比特 C 表示对面的腿对。每个数组有三组七个子集和的幂。`v20backgap12_pre` 逐组按有理线性关系分式化。各次重标号后，调节量 \(r^{a\eta}s^{c\eta}\) 取 \((-2,3,-1)\) 的有序二元抽样平均。

由 \(A_7 B_7-C_7=1\)，可递归拆掉 \(A_7,C_7\) 共同分母。第一轮把至少四个横向分母且 B 分母种数小于 A 的项反射。没有 B 分母的像无尺度。含 B 分母的像在 `v20backgap12_mirror` 中按新轨道重排。反射会把调节量改变为含 \(\prod X_i^{\gamma_i}\) 的形式，用 `v20backrrone_zero`、`flip` 的单边对数及交点二阶项修正。这两张表只取维数 5、6。

第二轮只处理镜像表留下的五维项。把三个 C 同时在分母的项乘 \((C_1+C_2+C_4)/C_7\)，重新分组后按 `v20backgap12_recast.action` 的判据交换 A、B。补偿统一取 `v20backrrone_second` 的原值减像值。这样两阶各只剩四个五维族，另外产生的四维族取 `v20backdual_s`，后者也给出了 k=2 的五维星形族。

## 精确推前与伪奇点

令 \(t_i=v_i p_i\)，逆幂用 Schwinger 参数，正幂用辅助参数导数。\(p\) 的二次型矩阵记为 \(M\)。定义 \(U=\det M/\prod v_i,\ V=v^T\operatorname{adj}(M)v/\prod v_i\)。对横向齐次度 \(-k'\) 的标量项，固定一条参数为 1 后，被积式核心为
\[
 (rs)^h\,\Gamma(k'-2h)\,U^{2h-k'}V^{k'-3h}
 \prod_j\frac{\lambda_j^{n_j}}{\Gamma(n_j)}.
\]
其余参数采用对数测度。分子来自 `v20backgap12_gauss.H` 的多重导数。这里 \(k'\) 可能因分式拆解而不同于 \(k\)。

每次沿正射线积分后，结果形如 \(T\,Y\)，\(dY=b\sum M_i\,d\log f_i\,Y\)。`v20backgap12_compress` 对 T 各矩阵元精确通分，再逐项除去公因子。将有理系数行向量的张成空间在所有右乘 \(M_i\) 下闭合，得行基 \(E\)，故 \(EM_i=N_i E\)。只传播 \(EY\) 就足够。若 \(N_i=0\) 且 T 已无该因子，可以完全删除相应字母。此法在 \(A_1 A_6 C_1 C_2\) 先后消去 \(2+x+y\)、\(1+2y\)。

\(A_1 A_7 C_2 C_4\) 的末轴仍有 \(y=1\) 交叉。其连接只有 \(0,1,-1\) 三个有限极点。`v20backgap12_cross` 在 1 分段，前段换 \(u=1-y\)，后段换 \(u=1-1/y\)，都化成 \(0,1,2\) 字母。交点切向速度的绝对值同为 1。对每个有理插值点精确检查交点常数 \(H\) 满足 \(M_1H=0\)，另检查乘回矩阵至少带 \(b^2\)，因此权四足以得到有限项。两段合并后 \(\ln 2,\operatorname{Li}_4(1/2)\) 消失。

## 断点与检查

每个 `blocks[str(k)]` 中 `exact_subtotal` 汇总所有已解项，`sources` 固定文件及 SHA-256。只需再加 `complement` 中各族一次。`rows` 存颜色整数、21 个幂、从 \(b^0\) 起的有理系数，`fs` 是零起点的横向分母索引。

| k | 剩余四维 | 剩余五维 | 合计行 |
|---|---|---|---:|
|3|A1_A2_A7、A3_C1_C7、m_A3_C1_C2|无|16|
|2|A1_A2_A7、A3_A5_C2、A3_C1_C7|m_A1_A6_C1_C2、m_A1_A7_C1_C2|798|

把余项的独立扇区数值高极补进来时，首极与外部目标最大差分别是 0 和 \(5.76\times10^{-10}\)。`diagnostic_mixed_high_poles` 只给两档数值诊断，不能据此推断单极或常数。独立五维旧坐标合计对新解析组的双最高极最大差见 `checks.second`。格点变化不构成误差界。

在项目根目录用 Python 3.12，路径设为 `build/lib;src`，单线程。`python tests/v20backgap12_check.py` 校验归档。`python src/v20backgap12_checkpoint.py` 重新汇总。低成本解析示例为 `python src/v20backgap12_run.py 3 A1_A6_C1_C2`。五维余项续算命令为

```powershell
python src/v20backgap12_run.py 2 A1_A6_C1_C2
python src/v20backgap12_run.py 2 A1_A7_C1_C2
```

本轮按收尾要求停在前一命令的第二条 Schwinger 轴，未将部分运行计入。有大量多项式分子时，这条轴在逐单项式递推中开销较大。可改为按活动分母幂分组，把其余变量上的多项式整体推前。四维剩余核可从 `complement` 直接读取，四维续算入口见 `v20backrrone_stage`，仍需找到可积坐标。所有补表齐备后用 `python src/v20backgap12_join.py` 汇总并检查外部首极。
