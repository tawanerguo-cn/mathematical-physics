# 第 20 轮交接状态

本轮已按要求收尾，无运行中的计算批次。先读[研究总结](report_v20.md)。原始包为 EEC_NNLO_research_v19.zip，SHA-256 为 c6fa7ccb46ff66e7fd3a64c65999773c8a877af746f20e50eb1d848bcf80c067。[旧清单](SHA256SUMS_v19)中的 3,053 个文件保留原字节。README.md、STATUS.md 和 report.md 沿用历史版本。当前入口是 report_v20.md。

## 快速回读

本轮在 Windows 的 Python 3.12.12 下运行。[恢复记录](results/v20recovery.json)包括旧包检查和四个 v19 测试。实际 NumPy 为 2.4.1，旧 requirements.txt 记为 2.3.5。其余主要版本是 SciPy 1.17.0、SymPy 1.14.0、python-flint 0.9.0、mpmath 1.3.0。C++ 批次使用本机 MinGW。完整重新生成某些积分还用到原生编译器和内存限制模块，分项文档另列。归档不带本机 Python 环境和可重建的 build/ 工作目录。

已有依赖时，从 eec_nnlo 目录运行以下只读检查。只需审阅现成符号表时可以直接打开 JSON。

~~~powershell
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python tests/v20_release.py
~~~

检查会从现成的独立切口表重建小角两行、背对背已核的五行，对照端点、两套位移、C 矩与九点表，并检查候选结果未混进确认表。本轮通过了此检查，没有重新执行几千份源码和测试中的全部生成流程。重新生成文件时请在工作副本操作。归档与解压项目保持同级时，另用 python src/v20pack.py verify 核对压缩文件 CRC 和 SHA-256。

## 已有结果与具体缺口

| 方向 | 本轮落点 | 下一次从哪里接上 |
|---|---|---|
| 整分布 | [全部端点](results/v20closed.json)、[两项守恒矩](results/v20hmomjoin.json)已给出 | 新结果必须沿用 Born、dz 及同一加分布区间 |
| 小角 | [两行全七色](results/v20rjoin.json)与 [下一行双对数](results/v20rlog_n1.json) | 先补 \(z^2\log^2 z\) 的 [354 个中间簇](derivations/v20rpair_resume5.md)。径向 N=5 的后四色完成，前三色 43/171 批已存，另有[断点压缩包](results/v20rpair_resume5.zip)。恢复时使用原脚本的 N 和 n 对应关系 |
| 全角 | [绝对级数](derivations/v20analytic.md)、[单级数](derivations/v20rglobal.md)、[递推存在性](derivations/v20rholonomic.md) | 高阶生成仍是主要成本。可从[二次径向方程](derivations/v20rpair_cubic.md)和[积分核](derivations/v20rpair_cut.md)继续。裸实虚 11 已到[权六](derivations/v20w11.md)，整支降至五尚无证明 |
| 背对背高对数 | [五次、四次对数全色，三次对数三色](results/v20backsolve.json) | 另四色三次对数先解下列冲突。完整二次、一次和常数尚未闭合 |
| 数值对照 | [开角九点](results/v20nine.json)、[直接矩](results/v20cmjoin.json)、[插值矩](results/v20cmnine.json) | 检查直接矩与文献差异。历史临时表不能替代正式九点及其哈希 |

### 背对背的下一处判别

1. **先解决实虚硬支的重叠。** [辅助参数诊断](derivations/v20backr1s_chi.md)保留了 151 个族色和 23 个标量，\(\chi=-1/3\) 给出的 \(b^{-4}\) 候选在 FFA、FAA 为 \(15/8,-75/32\)，与独立约束冲突。另看 \(\chi=0\) 的 49 个候选。[硬支说明](derivations/v20backm1rv.md)给出权重和组合。在这两处弄清之前，五味 \(d_3\) 不能当作物理结果。可从 v20backr1s_ibsym.py、v20backr1s_red.py 和 v20backm1rv_checkpoint.json 接续。[硬支断点包](results/v20backm1rv_resume.zip)可在新项目根目录解压，内含 alpha3 和 pinch4_1016 两份原始表。[直接两线泡](derivations/v20backxbub.md)不含三线降阶后的附加泡。
2. **用另一条路径核对。** [实虚斜率 3](derivations/v20backr3.md)的一次对数已完成 337/360 条公共边，剩 G11 的 23 条。无对数项只做完 41/64 个预处理组。[斜率 2](derivations/v20backr2.md)主积分已到 67/81 组，缺 8 个 D 和 6 个 T 五边形。后续驱动只通过语法检查。重合项的双对数和单对数已核。
3. **补低次对数的双实输入。** [中心间隔](derivations/v20backgap12.md)次幂缺 5 族，首幂缺 3 族。[剩余积分清单](results/v20backgap12_partial.json)的 complement 只加一次。[已装配小计](results/v20backrrone_partial.json)仍缺这些项。[同侧三腿](derivations/v20backfan_same.md)已存 9,254 个三维面，四、五维合计 3,773 个非零面，未完成低维余积分和[镜像补偿](derivations/v20backrrone_zeromirror.md)。首个幂修正的常数项还需硬面和各斜率的有限部。
