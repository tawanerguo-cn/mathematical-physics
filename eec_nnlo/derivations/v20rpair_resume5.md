# 三体簇 \(N=5\) 的结果、断点与恢复

对应物理 \(z^2\) 次幂。本轮只算 \(b^{-6}\) 至 \(b^{-2}\)，不含单极和有限部。

- [四个已完成颜色](../results/v20rpair_pole5_partial.json)包含 \(FFf,FAf,Fff,S\)，其中 \(Fff\) 的三体簇在原始输入上恒为零。合并另两个中间斜率和虚修正，[56 个极点与高次对数约束](../results/v20rpair_high5_partial.json)全部通过。三组非零颜色的终端整数批先加总再乘公共矩表，与逐批计算的两图结果[逐阶一致](../results/v20rpair_audit5_partial.json)。
- \(FFF,FFA,FAA\) 先对相同的原迹源求[九个整数方向](../results/v20rpair_multi5.json)。每一个方向的表是整数线性组合的积分，对物理三色的贡献由 direction 给出。分解后按原始三个分量和各 \(b\) 幂逐一重构，474945 个不同索引无差异。以行列式展开的单项式个数加权，工作量从 1427506405 降到 1205209213。这一比例不是实测运行时间之比。
- 本轮在两个完整分组输出落盘后结束。方向 10 的 0 至 2 批及方向 12 的 0 至 39 批已完成，共 43/171 批、101229 条源记录。还缺 128 批。批数不能直接折算成时间或三个物理颜色的完成百分比。下一批初始化形成的空日志或 .part 不作为结果。未将未完成的三个物理颜色置零，也未给出五味总和。
- [断点清单](../results/v20rpair_resume5.json)给出各组的原始输入摘要、行数、输出名与日志摘要。[断点包](../results/v20rpair_resume5.zip)含九个方向的源文件、一个公共轴表和 43 份整数终端表。文件以原始字节保存。打包后已按 SHA-256 回读核对。所有原始运行日志留在 results 下。
- [单面证明](v20rpair_faces.md)说明先积径向尺度的算法。[二次方程](v20rpair_cubic.md)及[物理角母函数](v20rpair_cut.md)是独立的解析进展。另有[唯一硬掩码 24 的全部阶](v20rpair_m24.md)及[23 组支撑的四矩约化](v20rpair_tail.md)。这两类子集已包含在完整源输入中，不应再次加到数值表。

## 只核验现有文件

在项目根目录的 PowerShell 下，使用仓库已有的 Python 3.12 和依赖环境。第一条脚本只读断点，第二条脚本在已有终端记录上重做精确比较，第三条重做四个颜色的闭合检查。均不启动后续三胶批次。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
python src/v20rpair_checkpoint.py
python tests/v20rpair_audit5.py 3 4 6
python tests/v20rpair_high.py 5
~~~

## 另行续算时

下面的计算本轮未继续。用保存的完整分组恢复时保持默认分批，不设置 V20RPAIR_COST_CAP。脚本在每个有求值任务的进程上安装 950 MiB 守护。先恢复轴表和已完成的分组，再准备带 GMP 的 C++17 整数核。已存在的文件必须与断点字节一致，恢复程序不会覆盖不同的文件。若已有同版本的 build/v20rpair5support.exe 可跳过构建。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
$env:V20RPAIR_MODE="support"
python src/v20rpair_checkpoint.py --restore
python src/v20rpair_dbuild.py
python -u src/v20rpair_multi5.py 10 11 12 13 14 15 16 17 18
python src/v20rpair_multi5.py physical
python src/v20rpair_polesum.py 5
python tests/v20rpair_audit5.py
python tests/v20rpair_high.py 5
~~~

供重新构建输入的脚本是 src/v20rpair_multi5.py prepare。若使用上述断点，无需重建源。输出采用原子替换，只有完整 .out 会被重用，进程中断留下的 .part 会在续算时重新生成。完整求和后应以 v20rpair_pole5.json 中的 complete 及 missing 字段为准。
