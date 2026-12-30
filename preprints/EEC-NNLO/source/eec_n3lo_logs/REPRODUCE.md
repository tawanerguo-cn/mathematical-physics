# 复算说明

所有路径从含本文件的目录算起。提供的证据分三层。第一层重读、核对已保存的证书。第二层从原始支撑重算秩和切口对应。第三层从图生成重新做极射线搜索。只有第三层重新检验组合穷举有没有漏项。三层都无法代替正文对积分和切口的解析证明。

## 这次实际核对了什么

本阶段在一个空的结果目录中分批重建，后续章节完成后补算新增或改动的表。重建目录和正式目录分别通过汇总检查。逐份比较使用 [regenerate.py](src/regenerate.py) 的 `compare`，规则与 `--compare-only` 相同。141 份顶层 JSON 和 JSON.GZ 全部通过，另逐份比较原始字节也全部一致。 [逐表记录](evidence/staged_comparison.json)中的 SHA-256 对应重建结果解压、解析并按 [common.py](src/common.py) 编码后的对象。`manifest.sha256` 则针对交付文件原始字节，含压缩文件本身。两种摘要用途不同。

另一次从旧试包开始的重复计算在已有 33 份顶层结果时停止，未计作整包重建。最终包没有重跑从空目录到 `--deep` 的整条流程。本文的复算范围也不包括对非紧积分延拓或全场种 Ward 恒等式的自动证明。有关条件集中见[第 132 节](derivations/132_sixth_result.md)。

## 环境

本机使用 64 位 Windows、Python 3.12、GCC 13 的 g++、[锁定的 Python 版本](requirements.txt)。推荐在独立环境执行下列 PowerShell 命令。避免使用 Python 的 `-O`，证明检查以断言报告错误。C++ 部分需要 GNU C++17、编译器内建位运算和 128 位整数。

~~~powershell
python -m venv .venv
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -r requirements.txt
$env:PYTHONUTF8 = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
g++ --version
& $py -B src/build.py
~~~

若使用已装有依赖的环境，可将 `$py` 设成该解释器的路径。安装到本目录 `build/lib` 的 python-flint 也能被找到。所有运行命令采用 `-B`，不生成字节码缓存。临时文件存放在本目录的 `.tmp/.tmp_n3lo_logs`。程序不会读写上一级的 v20 或 v21。

## 已存结果与快速核对

~~~powershell
& $py -B src/package.py check
& $py -B -m unittest discover -s tests -v
& $py -B src/verify.py
~~~

文件完整性检查只用 Python 标准库。单元测试覆盖小型精确算例、输入约定与证明中几种容易误用的推论。第三条从 [results](results) 读取正式表，重算统计量、检查整数及有理见证、关联表和若干有限恒等式，最后与 [verification.json](results/verification.json) 对照。它也要读取大表，耗时会明显长于单元测试。默认不会改写正式记录。带 `--record` 会刷新目标结果目录的汇总，通常无需使用。

~~~powershell
& $py -B src/verify.py --ranks
& $py -B src/verify.py --catalog
& $py -B src/verify.py --deep
~~~

前两项分别增加四阶原始面、秩与拉取次序复查，以及带标号图清单交叉检查。最后一项包含两者，并重做硬标号还原、长链秩、系数、多个射线匹配与切口测试。它仍读取已经搜出的射线。能量权线性不等式的可行点可由浮点规划提出，写入结果的是经逐项严格检查的有理数。读表与完全重建分别验算这些点。

## 独立重建

选一个**空的**结果目录。完整计算涉及多次 C++ 编译和大规模整数枚举，按小时计。并发数可下调。遇到错误时先看返回码和最后一项任务。

~~~powershell
& $py -B src/regenerate.py --out recomputed --jobs 5
if ($LASTEXITCODE -ne 0) { throw "rebuild failed" }
& $py -B src/verify.py --out recomputed --deep
& $py -B src/regenerate.py --out recomputed --compare-only
~~~

主程序会重建四阶及低阶目录、两类味数骨架、补充包的示例、五阶固定图及完整移动位置、六阶各类筛选和相应证书。五阶图清单会另生成在目标目录的 `order5_catalog` 中，与随附的冻结清单逐份比较。结果与 [results](results) 的顶层 JSON / JSON.GZ 逐份核对，压缩头和非物理的环境信息不作判据。精确表按排序键编码的 JSON 比较，允许不同的有效有理可行点。浮点求积采用 [regenerate.py](src/regenerate.py) 中明列的容差，且同时复核残差。原包的原始字节摘要及七份输出内容须匹配。

中断后的 `--resume` 复用已完成分块及表格。修改生成算法后请用空目录及默认的不复用模式。若要完全排除旧编译缓存影响，在新路径解开本目录的交付包后重建。不要在同一项目路径同时开两份完整重建，部分 C++ 编译和检查点使用相同的临时路径。

## 可单独运行的项目

~~~powershell
& $py -B src/coefficients.py --n -1 --k 4 --digits 50
& $py -B src/coefficients.py --n 0 --k 6 --logs-only
& $py -B src/side_replay.py --out side_recomputed
& $py -B src/higher_checks.py
~~~

系数程序使用 \(a=\alpha_s(Q)/(2\pi)\) 并提取 \(C_F(T_F n_f)^{k-1}\)。单个查询只打印结果。两参数均缺省时会重建样表，请额外指定 `--out 另一个目录` 以保留原件。提供小数时同时给出误差控制。高阶计算得到的是解析公式的推论。三阶与归档核验，四阶以上目前没有全谱对照。

补充包的复跑只处理 [evidence/EEC-cut-checks.zip](evidence/EEC-cut-checks.zip) 这个固定 SHA-256 的文件。程序取出清单内的 11 个 Python 文件与两个数据文件，在独立临时目录运行随包的计算入口，与压缩包中的输出比较。校验已有结果无须执行此步骤。另见[本项目独立计算](src/side_join.py)。

[扩展复算脚本](src/extensions.py)衔接五、六阶表格。[六阶检验](src/higher_checks.py)依赖前面的支持和对照记录。同名子模块的单独复算如果依赖其他表格，需在 `--out` 指向的目录中放齐这些上游记录。具体的记录字段与筛选条件见[推导索引](INDEX.md)。

以下三项另行核验六阶分段积分中的局部恒等式，不生成独立结果表。最后一项同时检查 1,215 组相位、4 个高斯等式与 240 组积分矩。

~~~powershell
& $py -B src/m11_d.py
& $py -B src/m11_split_d.py
& $py -B src/mixed_ward.py
~~~

## 输入的来源与用途

| 目录或文件 | 内容及证据作用 |
|---|---|
| [evidence/original](evidence/original) | 恢复的早期运行记录，用于对照图、射线与切口数量 |
| [evidence/initial_chart](evidence/initial_chart) | 早期坐标表示留下的输出，供检查换到物理坐标后的差异 |
| [evidence/order5_catalog](evidence/order5_catalog) | 五阶支持及带标号清单的冻结副本，可由 [target_catalog.py](src/target_catalog.py) 重新生成 |
| [evidence/v20ffcol.json](evidence/v20ffcol.json) | 旧版最高味数解析列的只读副本，用于三阶回代 |
| [evidence/EEC-cut-checks.zip](evidence/EEC-cut-checks.zip) | 用户提供的独立四阶例子，原包未经改写 |
| [src](src)、[tests](tests) | 计算源码、检验与小型回归测试 |
| [results](results) | 正式记录。临时分片和性能缓存无需随包分发 |

开角谱的端点接触项没有写入任何表格。程序使用的分母支持、锥、原始图键和轨道代表是不同的计数单位，不应把它们相加或用于物理加权。
