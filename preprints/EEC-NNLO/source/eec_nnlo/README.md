# v19 本地迁移检查点

先读 [停算状态与本地启动](report_v19.md)。项目尚未解完，以下保留 v18 和更早记录。

# 第十八轮复算入口

[任务](EEC_NNLO_Codex_Prompt.md) · [报告](report_v18.md) · [状态](STATUS.md) · [五体减除](derivations/v18physical.md) · [分离图积分](derivations/v18split.md)

Linux x86_64，Python 3.12，依赖见 requirements.txt。完整回归先核 SHA256SUMS。单轮快测在已安装依赖后运行。重算会更新同名表，请在副本运行。三色五味例程只含裸 RR 的 44 个原始分离形状，输出 b 的 −6 至 0 次。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v18.sh
python src/v18eval.py 0.5 C_parameter --nc 3 --nf 5
~~~

使用归档 v16group 和 v18cert 生成相空间内点、面投影、C 权和逐点内角的减除核。仍须积余变量。

~~~bash
python src/v18physical.py
python src/v18face.py && python src/v18tensor.py
python src/v18flow.py && python src/v18flow_check.py
python src/v18precise.py
~~~

重建消幂证书与四体实虚几何时需要 PyNormaliz。末两程序验证局部角核。

~~~bash
python -m pip install --target build/lib PyNormaliz==2.24 --no-deps
python src/v18cluster.py && python src/v18cancel.py && python src/v18cert.py
python src/v18rv_geom.py && python src/v18rv.py && python src/v18rv_unit.py
~~~

从原始迹到全部分离图、九角及 C 权。direct 独立求积，boost 用另一种角参量化，rawcheck 跳过多项式整除但共享径向求和。

~~~bash
python src/v18disconnected.py
python src/v18separate.py && python src/v18angular.py
python src/v18quartet.py && python src/v18answer.py
python src/v18direct.py && python src/v18boost.py && python src/v18rawcheck.py
~~~

[双软三共线](derivations/v18joint.md)、[同切第一矩](derivations/v18a.md) 的全量复算需 g++ 和 gfortran，沿用既有 v14、v17 硬核或按旧版命令编译。快测不需要编译。

~~~bash
for part in _exact _local _wall _check ''; do python "src/v18joint${part}.py" || break; done
python src/v5d5_build.py && python src/v6ab_build.py 5 10
python src/v18a_d.py && python src/v18a.py && python src/v18a_repair.py
python tests/v18a_test.py --full && python src/v18a_report.py
python src/v18a_arc.py && python src/v18a_disk.py
~~~

---

# 第十七轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [报告](report_v17.md) · [状态](STATUS.md) · [商空间积分](derivations/v17quotient.md) · [全域减除](derivations/v17global.md)

Linux x86_64，Python 3.12，依赖见 requirements.txt，C++ 与 Fortran 回调需 g++、gfortran。v16 的 2847 条校验和及恢复回归已通过，见 data/restore17.log。以下首条在干净解压副本运行。仅复算本轮可在依赖已备好时直接运行 quick_v17.sh。快测不需 PyNormaliz。全量重算会更新同名结果，请使用副本。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v17.sh
python src/v17probe.py FFf 3 3 7 7 15 23 --compressed
~~~

probe 默认计算 C 参数权的局部核，增加 --angle 0.5 可换为固定角。--compressed 使用重嵌入约化表，默认读原始全维真分子。两表的单个形状数值无须相同。局部核需继续对剩余 dlog 参数积分。

从原始全图到全角最高极，使用归档的 v16 扇和几何证书。若要重建扇可按下方 v16 命令运行，再将 build/fans16.gz 复制到 results/v16fans.json.gz。完整步骤为

~~~bash
python src/v17third.py
python src/v17face.py && python src/v17beta.py
python src/v17q.py && python src/v17beta.py q
python src/v17exact.py && python src/v17corner.py
python src/v17check.py && python src/v17check_double.py && python src/v17check_moment.py
python src/v17audit.py
~~~

下面两组命令分别复算全域平移和物理局部反项。只有重新求矩方向的 momentfan.py 需要 PyNormaliz。若沿用归档的 v17momentfan.json 可跳过前两条。

~~~bash
python -m pip install --target build/lib PyNormaliz==2.24 --no-deps
python src/v17momentfan.py
python src/v17endpoint.py && python src/v17zeros.py
python src/v17global.py && python src/v17shift.py
python src/v17joint.py && python src/v17joint_match.py
python src/v17joint_check.py && python src/v17joint_local.py
python src/v17a.py && python src/v17a_angle.py
python src/v6ab_build.py 5 10
python src/v17a_match.py && python src/v17a_pair.py
~~~

---

# 第十六轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [报告](report_v16.md) · [状态](STATUS.md) · [参数减除](derivations/v16newton.md) · [实际积分](derivations/v16linked.md)

在干净解压副本运行第一条。v15 的 2787 项 SHA256SUMS 和历轮恢复回归已通过，见 data/restore16.log。Python 3.12、requirements.txt、Linux x86_64、g++，五体回调另需 gfortran。快测读取几何证书，不需要安装 PyNormaliz。重算将更新同名数表，请在工作副本运行。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v16.sh
python src/v16local.py
python src/v16linked.py && python src/v16series.py && python src/v16moment.py
python src/v16group.py && python src/v16group_check.py
python src/v16group_cover.py && python src/v16group_phys.py
python src/v16joint.py && python src/v16joint_gate.py
python src/v16joint_sector.py && python src/v16joint_weight.py
python src/v6ab_build.py 5 10 && python src/v16a.py && python src/v16a_pair.py && python src/v16a_raw.py
~~~

全几何重算用下列命令。v16fan.py 生成 build/fans16.gz，按 results/v16all.json 的顺序每行一个锥表。若仅复核，可用 cp results/v16fans.json.gz build/fans16.gz 代替生成。重新作置换约化后运行 v16group_cover.py 时需有 v16all.json。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
mkdir -p build
python -m pip install --target build/lib PyNormaliz==2.24 --no-deps
python src/v16all.py && python src/v16fan.py && python src/v16verify.py
python src/v16atlas.py && python src/v16bound.py
python src/v16rawbound.py && python src/v16fifth.py
python src/v16cube.py
~~~


# 第十五轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [本轮报告](report_v15.md) · [角核](derivations/v15gauss.md) · [积分减除](derivations/v15forest.md)

原包解压后运行第一条，校验清单并执行各轮快速回归。v14 的 2737 项清单和恢复回归已通过，见 data/restore15.log。其余重算命令在工作副本运行，将更新同名结果。沿用 requirements.txt，Python 3.12，Linux x86_64，g++。仅重建原始回调需 gfortran。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v15.sh
python src/v15kernel.py && python src/v15pivot.py && python src/v15star.py
python src/v15inventory.py
python src/v15gauss_reduce.py && python src/v15gauss_run.py && python src/v15g_moment.py
python src/v15forest.py && python src/v15angles.py
python src/v15joint.py && python src/v15joint_integral.py
python src/v15wall_run.py && python src/v15wall_moment.py && python src/v15wall_exact.py
python src/v6ab_build.py 5 10 && python src/v15a.py && python src/v15a_raw.py && python src/v15a_match.py
~~~

首次运行通用角核可读 results/v15kernel.json 对照。pair 从 0 开始，传播子为位掩码，u 按不同掩码给一个值，重数另带。不得把固定参数下的 trace 当作积分值。


# 第十四轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [本轮报告](report_v14.md) · [三共线](derivations/v14triple.md) · [混合](derivations/v14mixed.md) · [方向](derivations/v14direction.md)

在原始解压目录运行第一条命令，核对 SHA256SUMS 并复跑各轮回归。v13 的 2688 项清单及原始恢复回归已通过，见 data/restore14.log。重算在工作副本进行，会覆盖同名数表。Python 3.12、requirements.txt、Linux x86_64、g++ 支持 __float128。原始第一矩回调重建另用 gfortran。快测无需重建五体库。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v14.sh
python src/v14strip.py && python src/v14fraction.py && python src/v14direction.py && python src/v14base.py
python src/v14quad.py && python src/v14triple.py && python src/v14spin.py
python src/v14mixed.py
python src/v14weld.py && python src/v14radial.py && python src/v14shift.py
python src/v14soft.py && python src/v14softradial.py
python src/v14wall_run.py && python tests/v14wall_test.py
python src/v6ab_build.py 5 10 && python src/v14a.py
~~~

重算 v14mixed 和 v14triple 牵涉全标号高精度求和，勿同时构建同名动态库。快速回归重新计算符号恒等式、径向和角积分，五体直接迹使用存档。

# 第十三轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [报告](report_v13.md) · [单面](derivations/v13lift.md) · [双面](derivations/v13double.md) · [有限转换](derivations/v13scheme.md)

在原始解压目录中第一步运行恢复回归。v12 原有 2648 项清单和恢复回归通过，见 data/restore13.log。Python 3.12、requirements.txt、g++ 和 Linux x86 长双精度。快测会编译方位核。重算会更新相应存档，在工作副本执行。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
bash tests/quick_v13.sh
python src/v13spin.py && python src/v13double.py && python src/v13integral.py
python src/v13local.py
python src/v13wg.py && python src/v13cs.py
python src/v13scheme.py && python src/v13series.py
python src/v13wall_run.py && python src/v13wall_tail.py
~~~

第一矩原始回调重算另需 gfortran，使用既有 v6ab 生成器。快速测试使用包内存档，可独立复算解析式与轨迹。

~~~bash
python src/v6ab_build.py 5 10
python src/v13a.py
~~~

任意开角的三体转换（只对四五体余项之和，不能当作 C）可用下式。按 FFF、FFA、FAA、FFf、FAf、Fff 排列。

~~~bash
python -c "from v13series import solve; print([x.str(23) for x in solve('0.37')[2]])"
~~~

---

# 第十二轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [报告](report_v12.md) · [连通极点](derivations/v12pair.md) · [碰撞面](derivations/v12ang.md) · [第一矩](derivations/v12a.md)

在新解压的 eec_nnlo 下先执行第一行。Python 3.12，见 requirements.txt。v11 的 2615 项校验及历轮恢复快测通过，见 data/restore12.log。新增运算摘录在 data/v12run.log。重算会写结果，校验原始清单请使用干净副本。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
bash tests/quick_v12.sh
python src/v12gg.py
python src/v12pair.py
python src/v12gluino.py
python src/v12angles.py
python src/v12finite.py
python src/v12ledger.py
python src/v12ang.py
python src/v12angv.py
python src/v12soft.py
~~~

另复算 A40 旧回调对照时，按 v10 编译环境先执行 python src/v10a_build.py 16 0，再执行 python src/v12a.py。回归不需要编译。以下为历史记录。

---

# 第十一轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [报告](report_v11.md) · [四体回冲](derivations/v11recoil.md) · [FFF 极点](derivations/v11fff.md)

在新解压的 eec_nnlo 内执行，先跑第一行核验 SHA256SUMS 和历轮快测。Python 3.12，依赖见 requirements.txt。单独重算会改写部分 JSON，原始清单应在干净副本上核验。第十轮 2566 项核验及恢复后快测通过，见 data/restore11.log。新计算输出摘录见 data/v11run.log。第二段完整重建四体带权积分需要 g++，应先生成 w.hpp 再改幂次。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
bash tests/quick_v11.sh
python src/v11inclusive.py && python src/v11identity.py && python src/v11assemble.py
~~~

~~~bash
python src/v11col.py
python src/v11colcheck.py
python src/v11weight.py 14 21
python src/v11local.py
python src/v11residual.py
python src/v11power.py
python src/v11inclusive.py
python src/v11identity.py
python src/v11fff.py
python src/v11assemble.py
~~~

其余重建入口见[色算符](derivations/v11col.md)、[全色方向积分](derivations/v11ang.md)和[映射逆质量修复](derivations/v11a.md)。以下为历轮记录。

---

# 第十轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [报告](report_v10.md) · [三共线闭式](derivations/v10exact.md) · [统一投影](derivations/v10forest.md) · [第一矩](derivations/v10spectator.md)

在解压目录 eec_nnlo 内执行。Python 3.12，依赖见 requirements.txt。先执行首行校验原包和历轮回归。其余命令用于单独复算，重写结果后需要在新解压副本上校验原始清单。完整编译仅用于五体参考事件，快测不需编译。上一版 2502 项校验及恢复后快测已通过，日志见 data/restore10.log。第十轮快测和符号计算摘录见 data/v10run.log。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
bash tests/quick_v10.sh
python src/v10joint.py
python src/v10ibp.py
python src/v10exact.py
python src/v10validate.py
python src/v10forest.py
python src/v10sub.py
python src/v10boundary.py
python src/v10match.py
python src/v10spectator.py
~~~

独立重建命令见[有序子面及球算术](derivations/v10single.md)、[有限角全分子](derivations/v10ell.md)、[五体事件与反例](derivations/v10a.md)和[切前改权](derivations/v10spectator.md)。各自的原始输入和校验表均已归档。下文为历史记录。

---

# 第九轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [报告](report_v9.md) · [三共线](derivations/v9triple.md) · [双软](derivations/v9soft.md) · [第一矩](derivations/v9a.md)

解压后从 eec_nnlo 运行。第一行校验 SHA256SUMS 并执行历轮快测，Python 3.12 依赖见 requirements.txt。其余命令按需执行。完整重建在新解压目录依次运行，避免旧缓存。各专篇另列单共线、固定角、D5 和 A5 的复算命令。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
bash tests/quick_v9.sh
python src/v9soft.py
python src/v9dipole.py
python src/v9angular.py
python src/v9limits.py
python src/v9mixed.py
python src/v9triple.py
python src/v9factor.py
python src/v9shape.py
python src/v9ordered.py
python src/v9tc.py
python src/v9tc_check.py
~~~

下方第八轮脚本和表格供追溯，以本轮的方差诊断和状态为准。

---

# 第八轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [当前障碍](STATUS.md) · [报告](report_v8.md) · [全角投影与减除](derivations/v8overlap.md) · [条件迭代积分](derivations/v8angular.md) · [主表](results/v8b.csv)

从压缩包进入 eec_nnlo。Linux x86-64，Python 3.12，版本见 requirements.txt。先执行第一行，它按 SHA256SUMS 校验并从首轮跑到第八轮。其余为单独复核。程序仅在缺少依赖时尝试安装。日志见 data/restore8.log、data/v8restore_all.log 和 data/v8period.log。已有依赖时均可离线运行，复算归档主表不要求编译器。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
bash tests/quick_v8.sh
python -c "from v8b_join import evaluate; print(evaluate(obs='I0'))"
python -c "from v8b_join import evaluate; print(evaluate(obs=.5,N=3,nf=5,charges=(2,-1,-1,2,-1)))"
~~~

建议完整重算时另解压一份。以下第一组从项目中的 CDR 振幅重建所有三重条件积分，第二组检查交叠并生成双共线延拓的 Laurent 表。若只需复算给定核，可跳过 v8full 和 --generate，直接执行 python src/v8period.py。build 中的三个振幅缓存不进压缩包，修改上游振幅后用新解压目录重建。后两项全维多项式检查要重新合并树图。所有命令从 eec_nnlo 目录运行。

~~~bash
python src/v8trace.py --rebuild
python src/v8hermite.py
python src/v8full.py --rebuild
python src/v8period.py --generate
python src/v8prym.py
python src/v8alphabet.py
python src/v8weights.py
python src/v8split.py
python src/v8iter.py
python src/v8ell.py
python src/v8ellgm.py
python src/v8ellcheck.py
python src/v8elltensor.py
python src/v8elltensor.py --eps
python src/v8elljac.py
python src/v8ellbeta.py
~~~

~~~bash
python src/v8gram.py
python src/v8ideal.py
python src/v8corner.py
python src/v8double.py
python src/v8dcangle.py
python src/v8ds.py
V8DS_FULL=1 python tests/v8ds_test.py -v
python src/v8six_join.py
python src/v8b_join.py
~~~

[独立角验证](derivations/v8ell.md)、[六对原始求积](derivations/v8six.md)、[B 低切壳的编译和抽样](derivations/v8b.md) 各有完整说明。大规模重算用 g++、gfortran、libquadmath、libgfortran。项目的数值中心值按 Born、CDR、\(a=\alpha_s/(2\pi)\)。接口 v8b_join.evaluate 返回的 probe 是有符号窗或真矩。不能以 probe 充当 C_point，也不能把裸图或未减重的积分反项加到该值。

---

# 第七轮复算入口

[任务书](EEC_NNLO_Codex_Prompt.md) · [状态](STATUS.md) · [研究报告](report_v7.md) · [汇总数表](results/EEC_NNLO_v7.csv) · [新解析推导](derivations/v7energy.md)

从 zip 解出后进入 eec_nnlo，先读 STATUS.md 和任务书。Linux x86-64，Python 3.12，依赖版本在 requirements.txt。本轮只用本地资源。下列命令先核对 SHA256SUMS，再运行已有各轮的快速回归。若缺少数值库，脚本用 pip 在项目的 build/lib 安装缺项。需要从零装全部依赖时先运行 python -m pip install -r requirements.txt。重新编译五体数值核另需 g++、gfortran、libquadmath 和 libgfortran。仅复算主表用保存的随机副本。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
bash tests/quick_v7.sh
python -c "from v7join import evaluate; print(evaluate(obs='I0'))"
python -c "from v7join import evaluate; print(evaluate(obs=.5,N=3,nf=5,charges=(2,-1,-1,2,-1)))"
~~~

第二个示例为有符号窗。未提供的角度抛出异常。部分回归会更新结果文件，清单用于原始解压目录。已核对过清单且已重算过的目录可用 CHECK_MANIFEST=0 bash tests/resume.sh。扩展重建的命令如下，耗时明显高于快测。

~~~bash
python src/v7energy.py UV RRq RRs RRi RRg
python src/v7reduce.py 4 5
python src/v7loop.py RVs RVq RVg
python src/v7rvreduce.py
python src/v7verify.py
python src/v7phase.py
python src/v7twice.py RRq RRs RRi RRg
python src/v7third.py run
python src/v7li.py RRq-1 RRs-1 RRi-1 RRg-1
python src/v7curve.py
python src/v7jac.py
python src/v7gm.py
python src/v7ward_shared_check.py
python src/v7ward_all.py
python src/v7ward_join.py
python src/v7ward_six.py
V7DS_FULL=1 python tests/v7ds_test.py
python src/v7rv.py
python src/v7rv_shell.py
python src/v7rv_shell.py --low
python src/v7join.py
~~~

五体 A 低切重抽样参照[详细命令](derivations/v7a.md)，复算官方图形需要对应公开原文，直接使用已保存读数只需 [v7ref](src/v7ref.py) 与 [v7ref_jet](src/v7ref_jet.py)。其余核的独立性、精度与状态以 [STATUS](STATUS.md) 为准。本轮从早期版本恢复的日志在 [restore7.log](data/restore7.log)。项目打包命令为 python src/pack_research.py 8，其中数字改为尚未使用的目标版本。打包前更新报告与状态，该命令不纳入 build 或外部凭据。

---

# 第六轮复算入口

[本轮报告](report_v6.md)　[当前状态](STATUS.md)　[全色同窗与真矩](results/EEC_NNLO_v6.csv)　[固定角研究](results/v6fixed.csv)

本地 Linux x86-64、9 个逻辑核。使用 Python 3.12、requirements.txt 所列依赖、GNU C++17 / Fortran 14、libquadmath 与 libgfortran.so.5。主表的复算使用已保存的随机化副本，无需远程服务。解压后进入 eec_nnlo。先做清单核验，再跑会重写部分输出表的程序。

~~~bash
sha256sum --quiet -c SHA256SUMS
mkdir -p build
export PYTHONPATH="build/lib:src:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
bash tests/quick.sh
bash tests/quick_v3.sh
V4B_SLOW=1 bash tests/quick_v4.sh
bash tests/quick_v5.sh
bash tests/quick_v6.sh
V6_SLOW=1 bash tests/quick_v6.sh
~~~

前四组的[恢复记录](data/restore6.log) 和第六轮[从独立解压目录的扩展回归](data/v6clean.log) 已保存。最后一组需编译器，会重算带调节的 Green 函数对照及双软、共线、角度峰值测试。不能把保存副本的复算等同于从头重新生成所有抽样点。

~~~bash
python src/v6join.py
python src/v6fixed.py
python src/v6ordered.py
python -c "from v6join import evaluate; print(evaluate(obs=.5, N=3, nf=5, charges=(2,-1,-1,2,-1)))"
python -c "from v6join import evaluate; print(evaluate(obs='I0', cut=1e-7,dc=1e-7)['probe'])"
~~~

evaluate 只取表内中心的有符号窗或 I0。更改颜色数时 probe、SE_cov 和 weighted_ 按新权重计算。cut 取 1e-4、1e-5、1e-6、1e-7，控制 A、B 四五体，dc 另可取 1e-8，控制 D 五体。无切逐点接口 eec.C 仍对未完成总和抛出异常。七项原始抽样及构建命令见 [A 和 B](derivations/v6ab.md)、[C](derivations/v6c.md)、[D 三、四体](derivations/v5join.md)、[D 新四体边界](derivations/v6rv.md)、[五体与角度算符](derivations/v6angle.md)、[交叠](derivations/v6ds.md)、[FFf](derivations/v6ff.md)、[S](derivations/v6sing.md)。Fff 使用 python src/v6nf2.py grid 重做 GPL 卷积。项目内数据和引用源码的权限见 [NOTICE](refs/NOTICE.md)。

---

# 第五轮复算入口

先读 [STATUS](STATUS.md) 与 [本轮报告](report_v5.md)。解压后进入 eec_nnlo。测试环境为 Linux x86-64、Python 3.12.16、g++ 14.2、GNU Fortran 14、requirements.txt 中的 Python 库，另需 libquadmath、libgfortran.so.5。快速回归只用 Python 依赖和 g++。在新目录中先核对文件清单，再运行会改写部分结果的程序。完整第三阶总和的接口仍会抛出 NotImplementedError。

~~~bash
sha256sum --quiet -c SHA256SUMS
mkdir -p build
export PYTHONPATH="build/lib:src:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
bash tests/quick.sh
bash tests/quick_v3.sh
V4B_SLOW=1 bash tests/quick_v4.sh
bash tests/quick_v5.sh
python src/v5join.py
python src/v5strata.py
~~~

[恢复日志](data/restore5.log)与[第五轮扩展测试](data/quick_v5.log)在本轮实际运行。需要 gfortran 的扩展验证在系统路径放置 GNU Fortran 后执行。全量重建的符号程序和批次命令分别见 [D、E](derivations/v5dp.md)、[A、B、C、F](derivations/v5cp.md)、[UV](derivations/v5uv.md)、[第三色层](derivations/v5c.md)、[五体](derivations/v5d5.md)、[分区](derivations/v5d5_tail.md)、[双软](derivations/v5ds.md)。归档版本和许可证见 [NOTICE](refs/NOTICE.md)。

~~~bash
V5CP_FULL=1 V5DP_FULL=1 V5DS_FULL=1 V5_SLOW=1 bash tests/quick_v5.sh
python src/v5dm.py grid
python src/v5probe.py g3 4
python src/v5d4_build.py
python src/v5rq.py build
python src/v5rq_quad.py build
python src/v5skew.py
python src/v5rq.py 18 30 4 2 236006
python src/v5rq_quad.py 2 18 30 4 236006
python src/v5d5_build.py
python src/v5d5_summary.py gate shell
python src/v5d5_tail.py
python src/v5soft.py build
python src/v5soft.py 130126 14 20 6 1 0 6 8
python src/v5soft.py 130126 14 8 2 0 0 6 8
python src/v5soft.py 140126 14 10 3 1 1 6 4
python src/v5soft_summary.py
python src/v5overlap.py build
python src/v5overlap.py 161623 14 24 7 1 0 6 2
python src/v5overlap.py 161623 14 8 3 0 0 6 2
python src/v5overlap_summary.py
python src/v5join.py
python src/v5strata.py
~~~

在五体构建后可运行以下独立的自由相空间测试。带物理核的两条命令仅用于复现不稳定的负检验。v5score_trial 需另加编译宏 RAWCUT。

~~~bash
python src/v5score.py build
python src/v5score.py data/v5score_free.jsonl 10 14 0 0.0003 4
python src/v5score.py data/v5score_mapped.jsonl 12 13 0.0001 0.0003 4
python src/v5score.py data/v5score_m5.jsonl 12 14 0.00001 0.00015 4
~~~

## 八核任务

三次高内存 CPU 批次均用 codex-colab CLI 调用。可局部复算三个生产任务，输出依次构成 results/v5remote.json、results/v5repeat.json 和 results/v5fix.json。v5join 只从前两批取 quad，重复角以后一次为准。只从最后一批取 moment。重新运行时使用当前已修正的核。用 v5bundle 打包后，若本机直接运行则在对应 build/v5jobs 子目录下调用 python ../../../src/v5fix.py 等程序，读取 v5fix.json、v5out.json、v5b.json。使用新的工作目录以防覆盖。所有重建的结果先在 build 中校验。

~~~bash
python src/v5d4_build.py
python src/v5uvgen.py
python src/v5bundle.py fix
python src/v5bundle.py remote
python src/v5bundle.py repeat
~~~

若已有授权的实例，以 fix 为例，以下为封装后的调用形式。start 在干净子目录中提交八进程任务，多次执行同一 start 只返回现有 PID。read 取当前快照，完成时有 9 条。运行中再次执行 read 即可。可按相同顺序验证 remote 的 24 条及 repeat 的 10 条。没有打包任何登录信息。若读数中断，已完成批次保留在实例工作目录。结束后只关闭本项目实例。

~~~bash
codex-colab new -s eec-v5-cpu --high-mem
codex-colab exec -s eec-v5-cpu -f build/v5jobs/fix/start.py
codex-colab exec -s eec-v5-cpu -f build/v5jobs/fix/read.py > build/checkfix.log
python src/v5bundle.py fix build/checkfix.log
codex-colab stop -s eec-v5-cpu
codex-colab usage
~~~

首批旧核在 .75 的第二组遇到非有限值。日志保留 [失败片段](data/v5remote.log)，此前 16 项均保留。将 \(UV-fH\) 等行列式在求值前展开为 \((b+c)(d+e)-fa\)，对 \(1-a_-\) 也改用等价正量，重算 .75、.25、.5、.99。完整的重建批次因使用当前源，条数会多于原始截断快照。v5fix 是修正折叠后的重算，已验证新解码器读回该批结果与归档一致。

旧直接矩及旧采样仅供反例复核。具体包括 v5d4.json 的 moment、v5repeat.json 的 moment、v5mom.json、v5probe4.json、v5rq_before18.jsonl、v5quad_2_*.jsonl。旧折叠可用编译宏 LEGACY5 复现。v5dm.json 中粗角网格在极端背对背点失稳，部分近端点的三体值为空。当前合并只用 v5join.py 中明确列出的文件。不能把旧试算的缺失项补零。历史版本的命令和说明保留如下。

---

# 第四轮复算入口

先读 [当前状态](STATUS.md)、[报告](report_v4.md)、[一般角直接法](derivations/v4direct.md) 和 [高维延拓法](derivations/v4global.md)。完整 C 仍会明确报错。程序按 Python 3、requirements.txt 固定版本依赖与 Linux 编写。重建整数扇形需要支持 C++17 的 g++。原始图和各项表已经随附。以下命令均从解压后的 eec_nnlo 目录运行。先检查发布清单，再执行可能重写输出的测试。清单不含运行时产生的 build 目录。

~~~bash
sha256sum --quiet -c SHA256SUMS
mkdir -p build
export PYTHONPATH="build/lib:src:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1
bash tests/quick.sh
bash tests/quick_v3.sh
V4B_SLOW=1 bash tests/quick_v4.sh
python src/eec.py 0.5
python src/v4assemble.py
~~~

前轮快测记录在 data/restore_v4.log。本轮从独立解压目录运行带慢检验的回归，见 data/v4clean.log。单独重建直接法所需的图表、几何、极点和验证可用以下命令。prepare 与 verify 分别重建压缩表和对照原图，用归档表时可跳过 prepare。v4prune.py 依次生成逐射线表和缩小后的极点表。profile 使用 Linux fork 及六个工作进程。

~~~bash
bash src/v4fan.sh
python src/v4certificate.py
python src/v4poles.py
python src/v4direct.py prepare
python src/v4direct.py verify
python src/v4prune.py
python -c 'import v4prune as p; p.joint()'
python -c 'import v4prune as p; p.joint(True)'
python src/v4direct.py demo
python src/v4direct.py bench
python src/v4direct.py uv 1
python src/v4direct.py uv faces 1
python src/v4direct.py uv faces raw 2
~~~

最后一条专门复现过度提幂导致的失败，勿将输出作为物理量。通用接口在 src/v4direct.py。先设置 ctx.prec 与 ctx.cap（例如 224 与 12），读取 arc=read()，可调用 use_faces(True) 选用已存的加强界，再迭代 compute(z,level,arc,select)。每次返回锥标识和各色 Laurent 系数，select 省略时遍历所有区域。有限层只供诊断。高层全图代价很大。单个区域的例子见 demo 函数。

解析延拓、固定点一圈约化与裸贡献交叉检查使用以下入口。大阶试验需要高精度和充足内存。旧映射失败记录为 v4continue_square.json。多次执行相同输出名的命令会覆盖运行结果，建议在新解压的工作副本操作。

~~~bash
python src/v4comparison.py
python src/v4analytic.py
python src/v4series.py
python src/v4continue.py 1280 8960
python src/v4jet_closed.py
~~~

完整图源及从零重建的细节见 [四夸克和 IBP](derivations/v4q.md)、[双胶子](derivations/v4g.md)、[树切割检验](derivations/v4test.md)、[四体反项](derivations/v4b.md)、[圈支路](derivations/v4b_loop.md) 及 [泡图](derivations/v4f.md)。第三轮以下文字保留历史约定。

---

# 第三轮复算入口

最新状态见 [第三轮报告](report_v3.md)、[分色状态](STATUS.md) 及 [机器可读状态](results/status_v3.json)。旧轮次中写的未解项按新状态更新。完整 C 仍会明确报错。

解压后进入 eec_nnlo，安装 requirements.txt 列出的依赖。使用系统 Python 时可直接运行。若 python-flint 在本地 build/lib，以下命令同样适用。重算含 C++ 的模块需 g++，部分独立 Fortran 比对需要 gfortran。已有结果和快测无需重新下载 EERAD3。

~~~bash
export PYTHONPATH="build/lib:src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c SHA256SUMS
bash tests/quick.sh
bash tests/quick_v3.sh
python src/summary3.py
python src/rr_cdr.py 0.5 --D 16 --J 2
~~~

SHA256SUMS 为发布快照清单，应在重跑生成器之前检查。长期复算的主要入口如下，均从项目根运行，旧的低阶表已包含在内。

~~~bash
python src/rr_all3_check.py
python src/cdr_project5.py q i s g
python src/cdr_direct5.py
python src/cdr_second5.py
python src/cdr_second5.py 16 2
python src/cdr_decay5.py
python src/cdr_decay_mb.py
python src/cdr_decay_check.py
python src/srv3_fan.py
python src/srv3_hull.py
python src/sbox3.py
python src/series3.py
python src/singlet_series3.py
python src/singlet3.py
python src/summary3.py
~~~

[全维测量](derivations/cdr_phase.md) 给出 CDR 基准和传播子展开。[55 个图对](derivations/cdr_decay5.md) 给出独立去几何截断的例子。[双实直接项](derivations/cdrq5.md)、[交换](derivations/cdri5.md)、[三胶子](derivations/cdrg5.md) 各有重新生成原始迹的命令。矩计算包含较长的精确代数步骤。初级线低阶系数可运行 python src/poly_rr3.py 1 1 2 6 和 python src/poly_v3.py 1 2 2。多项式规模随截断阶数增长很快。data/ 下 before_sym 标记的是保留的诊断，最终表使用对称化。singlet3.py 不带参数重组已有原始样本，原始序列用 python src/singlet3.py RR 17 24 6 和 python src/singlet3.py RV 13 12 6 重算。独立重复按种子编号固定。

---

# EEC 到三阶的研究检查点

先读 [STATUS.md](STATUS.md) 、[第二轮报告](report_v2.md) 和 [第一轮报告](report.md)。本目录同时有解析结果、精确积分核和不完整的颜色分量。入口不提供缺项置零的总和。

## 环境与最短复现

在本目录执行。实测 Python 3.12.16、g++ 14.2.0、Linux x86_64，9 个可见 CPU，约 9.7 GiB 内存。版本记录见 data/environment.log。常用依赖列在 requirements.txt。重新安装可用 python -m pip install -r requirements.txt，已有依赖可跳过。若只将 python-flint 安装在 build/lib，以下路径同样适用。

~~~sh
mkdir -p build
export PYTHONPATH="build/lib:src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
bash tests/quick.sh
python src/eec.py 0.5 --digits 16
~~~

~~~python
import mpmath as mp
import eec, distribution
mp.mp.dps=40
print(eec.leading_nf('0.5',digits=30))
print(eec.C('0.5',Nc=3,nf=5,part='nf2',digits=28))
print(distribution.terms())
~~~

leading_nf 的每一行依次是 A、B、C 各阶最高味数去色结果。eec.C 的 part 可指定 nf2、ab_secondary、ggg、singlet_qqg、NS_VV_antenna。末项含积分天线，只代表三体切割的有限组合，与 nf2 部分重叠。单独运行 python src/eec.py 时后三位以内的显示精度受所用后端限制。极近端点请传入十进制字符串，勿先用普通浮点做 1−z。

## 从核重新生成最高味数解析式

~~~sh
python src/lo.py
python tests/test_nlo.py --report
python data/nlo_poles.py
python src/ibp_pp.py --derive
python data/nlo_ss_derive.py
python tests/test_nlo_ss.py --report
python src/ps_generate.py
python src/ps_hpl_reduce.py
python tests/test_bubbles.py
python src/nf2_limits.py
python src/distribution.py
python tests/test_distribution.py
python src/nf2_bins.py
~~~

派生表都已提供。ps_generate 从八个角 IBP 系数开始计算，tests/test_endpoints_ps.py 对这八项重新作符号核验。tests/test_bubbles.py 做矩阵 GPL 与固定字母 HPL 对照并重写 results/nf2.csv。tests/test_distribution.py 含 50 位九的压力测试，耗时显著高于快速测试。更完整的独立路线如下。

~~~sh
g++ -O3 -std=c++17 -fopenmp src/bubbles.cpp -o build/bubbles
./build/bubbles 96 <data/nine_z.txt
g++ -O3 -std=c++17 -fopenmp src/bins.cpp -o build/bins
OMP_NUM_THREADS=3 ./build/bins 38 14
python src/ibp_regulated.py
python tests/test_ibp.py
python tests/test_endpoints.py -v
python tests/test_endpoints_ps.py -v
python tests/test_moments.py
python src/rr_master.py
python tests/test_rr_master.py
~~~

解析加权矩、接触项和 jet 匹配的复算次序见 derivations/moments*.md 和 data/moments_reproduction.log。原始三体 VV 和天线的各自命令见 derivations/ibp_vv.md、amplitude_qqg.md、amplitude_ggg.md。其结果不能相加。EERAD3 的重建、卡片和分箱说明见 derivations/reference.md。重做数值基准可执行 bash src/reference_run.sh smoke 或 bash src/reference_run.sh vv，完整模式耗时较长。

## 矢量 singlet

~~~sh
bash src/reference_rr_build.sh
python tests/test_singlet_fixed.py
python src/singlet.py
python src/singlet.py 0.5 9 4
~~~

无参数时合并高统计量的已存样本。后三个参数是 z、每组点数的二进制对数、独立随机化次数。9 与 4 仅测试端到端运行，精度较低。任意 z 的显式积分采用 src/singlet_fixed.py 和 src/singlet_box_mc.py。原始分量的统计参数见 [singlet_rv.md](derivations/singlet_rv.md)。重跑完整角度表和标量矩的命令如下，运行时逐一刷新对应结果文件。

~~~sh
python src/singlet_rv_mc.py 15 8
python src/singlet_rv_mc.py 12 8 angles
python src/singlet_fixed.py v 12 8 2
python src/singlet_fixed.py r 17 12 3
python src/singlet_box_mc.py 16 12
python src/singlet_box_mc.py 13 8 angles
python src/singlet_projections.py
g++ -O3 -std=c++17 -DSINGLET_CONTACT -fPIC -shared -Ibuild src/reference_rr_mom.cpp -o build/self.so
python src/singlet_self.py
g++ -O3 -std=c++17 -fopenmp src/singlet_pole.cpp -o build/sp
OMP_NUM_THREADS=3 ./build/sp 48 < data/nine_z.txt
OMP_NUM_THREADS=3 ./build/sp 32 1
python src/singlet.py
~~~

另有全局映射五体权重、独立不变量求值器及其完整命令，见 derivations/reference_rr.md 和 singlet_eik.md。后者部分早期小样本的“未含 RV 余项”指其单独子结果。整合程序以 singlet_rv.py 补足了该项。为防止误加，不同映射仅在匹配后相加。

## 来源与分发

bash src/fetch.sh 取八篇论文并用 pdftotext 转换，版本哈希在 data/papers.sha256。EERAD3 原始源码压缩包按 GPLv3+ 附在 refs/reference，内含 COPYING 和完整对应源代码。refs/mcfm 中保留 MCFM 10.3.1 的两个未修改代数输入及许可证，详见 refs/NOTICE.md。未附论文全文。涉及 arXiv 源码的额外交叉验证如需联网，使用各脚本的 SHA-256 校验。所有常用求值器和快速检查可离线运行。

## 附加复核

~~~sh
bash tests/suite.sh
python src/amplitude_exact.py
python src/amplitude_exact_checks.py
python src/amplitude_quad.py
python src/moments_sia.py
python src/moments_euler.py
python src/moments_sia_reduce.py
python src/moments_contacts.py
python src/assemble.py
~~~

suite.sh 逐脚本执行回归，耗时较长的 test_distribution.py 另行执行。amplitude_quad 需要 g++ 和 libquadmath。SIA 输入已解析到 data/moments_sia.json，全色接触项的五个未知系数见 results/moments_contacts.json。结果表的精度见报告和各项的误差列。用于交叉核对振幅源文的可选脚本会从 arXiv 下载源码。SHA256SUMS 校验发布时的内容，部分重算会刷新日志和数值表，应先校验再运行。

## 第二轮 · \(C_F^2 T_F n_f\) 与交换项

[第二轮报告](report_v2.md) 和 [初级匹配](derivations/primary_match.md) 给公式、切割归属与完成度。以下命令沿用开头的 PYTHONPATH 和 OPENBLAS_NUM_THREADS。以普通 Linux 进程并行，复算所有数值需比回归检验长得多。归档中包含原始 GPL 表、固定版本的两套参考代码所需文件和所有检查点。

~~~sh
bash tests/secondary.sh
python src/primary_result.py
python - <<'PY'
import mpmath as mp
from ab_secondary import components,distribution
from primary_result import polynomial,residual_required
import eec
mp.mp.dps=40
print(components('0.5',digits=26))
print(distribution())
print(eec.C('0.5',Nc=3,nf=5,part='ab_secondary',digits=26))
print(polynomial([1],color=(3,5)))
print(polynomial([1,0,-3,2]))
print(residual_required(.5))
PY
~~~

ab_secondary 是完整次级线 Abelian 真空极化类，独立于最高味数的颜色和拓扑。polynomial 返回 \(6z(1-z)\) 乘给定多项式的 \(C_F^2 T_F n_f\) 估计，系数按升幂。入口 eec.C 仍拒绝未指定部分的总和。全部三体、V、X 和单独积分过的 P 不能随意相加。

### 重建本轮数值表

~~~sh
python src/ab_secondary.py
python src/exch.py
python src/exch_validate.py
python src/exch_small.py
python src/exch_back.py
python src/exch_alphabet.py
python src/exch_linear.py
python src/primary_ss.py
python src/primary_ss_reduce.py
python src/assemble_secondary.py
python src/primary_fixed_mc.py 6
python src/primary_fixed_moment.py
python src/primary_h.py 6
python src/primary_h_check.py
python src/primary_match.py
python src/primary_slice.py
python src/primary_boundary.py
python src/primary_local.py
python src/primary_refine.py
python src/primary_match_moment.py
python src/primary_more.py
python src/primary_h_moment.py
python src/assemble_primary.py
python src/primary_beta.py --inputs
python src/primary_beta.py
python src/assemble_beta.py
python tests/test_primary_beta.py
~~~

重跑 P 之前需要第一轮的 results/ibp_raw.json。重跑 V 的矩需要 results/ibp_moments.json、longps_moment.json、abmom_higher.json。输入均已随附。独立的 68 位虚图抽查命令和从头生成极化张量的过程分别见 derivations/abrr_virt.md、abrr.md。参考分箱和软面诊断参照 derivations/nsref.md 和 soft_dual.md，内部链接程序需另装 gfortran。普通回归读取已保存的校验表。tests/secondary.sh 会重算若干表并检查两次装配，耗时按机器而异。

## 逐角数值重建 · 本轮后续计算

[夹角变换](derivations/angle_flow.md) 给出条件辐射 Jacobian、偏振核及局域质量减除。已获得去色的九个内角估计 [EEC_CF2Tnf_points.csv](results/EEC_CF2Tnf_points.csv)，每个角用真实测量约束。该表覆盖从零到一的虚度。旧的 EEC_CF2Tnf_decomposition.csv 和 residual_required 继续表示旧切片法的缺项分解。两表相互重叠。使用以下入口读取含 R 的估计。不会越过九个已有角度插值。

~~~sh
python src/assemble_flow.py
python tests/test_angle_flow.py
python tests/test_flow_result.py
python - <<'PY'
from primary_result import point
print(point(.5))
print(point(.5,color=(3,5)))
print(point(.5,mirror=True))
PY
~~~

按以下顺序从原始张量重建该批检验和结果。需要先有上文的逐项表、primary_match.json 等。每个高统计量任务默认六个进程，逐个执行可以减少内存占用。若只要核验主结果，可直接从已附的逐组样本运行 assemble_flow.py。

~~~sh
python src/angle_flow.py 17 16
python src/angle_flow_ss.py 15 12
python src/angle_flow_boundary.py 14 12
python src/flow_tensor.py
python tests/test_angle_flow.py
python src/flow_real.py 13 12 .5 pilot
python src/flow_real.py 16 24 .5 middle 641001
python src/flow_production.py 15 12 first 241000 0
python src/flow_production.py 15 24 integ 720421 1
python src/flow_layers.py
python src/flow_production.py 16 24 main 326711 0
python src/flow_audit.py
python src/flow_mirror.py
python src/assemble_flow.py
python tests/test_flow_result.py
~~~

计算其他实数内角的 R 时可使用 python src/flow_real.py 16 24 .37 other037 112001。程序按所给参数实际积分并将数据写入 results/flow_real_other037.json。文件只含 F0 和 R 的数值积分，整色还需在同角处计算其余项。早先五角试验 angle_flow_5z 与现在九角的程序使用相同算法和不同角度序号，存作独立采样记录。

## 第三轮的额外回归

在上述环境下，CDRG5_SLOW=1 bash tests/quick_v3.sh 会开启 Abelian 全多项式匹配。EX3_SLOW=1 python tests/ex3_checks.py Checks.test_nonzero_scale -v 使用精确传输检查同味交换的非零尺度。两项已分别在解压目录实际运行。Python 源码、原始数据与派生结果的哈希在发布根目录 SHA256SUMS 中。第一、二轮文档的同名命令仍按各自章节的依赖运行。
