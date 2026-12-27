# 在笔记本 WSL2 上复验

本次所有数值计算、整数检查、C 编译及哈希计算均在笔记本 WSL2 的独立工作副本完成。Mac 用来查阅参考文件、编辑和回传。未在 Mac 编译或进行数学计算。完整表格见 [RESULT.md](RESULT.md)，时序及失败修订见 [PROGRESS.md](PROGRESS.md)。

## 1. 保存范围与环境

* 本地成果目录为 `./`。
* 工作目录为 `./`。只读参考目录的两份 C 文件原样保存在 [originals](originals/)。程序和检查器在 [src](src/)，数据在 [data](data/) 和 [checks](checks/)，过程记录在 [logs](logs/)。
* 实际环境见 [environment.log](logs/environment.log)。Python 3.14.4，NumPy 2.5.5，SciPy 1.18.1，SymPy 1.14.0，Clarabel 0.11.1，ziglang 0.14.1。C 编译由 [cc.sh](src/cc.sh) 调用私有 Zig CC。极因子验算另链接 `/usr/lib/x86_64-linux-gnu/libgmp.so.10`。Mac 包不含远端依赖、编译缓存和二进制文件。
* [guard.sh](guard.sh) 记录起始资源并限制到 CPU 18、19、20，nice 19，OMP、OpenBLAS、MKL、Rayon 各 1 线程。可用内存低于 12 GiB 不开跑。执行程序时工作目录、缓存及临时目录均在本槽内。
* 守卫中保留了本次运行的绝对路径和截止时间。它在 2026-12-27 07:30 UTC+8 起拒绝新运行，并在 07:42 前结束仍在执行的命令。以下记录的是当次复验方法。以后在另行授权的时段复跑时，应在新的隔离副本中按其路径和授权期限配置守卫，保留资源检查。勿对已校验数据原位重跑生成程序。

## 2. 最短的独立证明检查

投影传输的两种判定只需 Python 标准库。不要加 `-O`。下列命令按工作目录记录。第一套从八个物理标号重建等式，在三次域上做消元。第二套使用不同三次生成元、不同的投影构造和特征多项式。只有最后一项的抽样检查需要数值库。

~~~sh
./guard.sh python3 src/exact_split.py checks/split_k_89_500.json --tamper
./guard.sh python3 src/exact_split.py checks/split_k_1_6.json --tamper
./guard.sh python3 src/split_charpoly.py checks/split_k_89_500.json checks/split_k_1_6.json
./guard.sh python3 src/exact_split.py checks/split_k_3561_20000.json --tamper
./guard.sh python3 src/split_kernel_cmp.py
./guard.sh python3 src/split_charpoly.py checks/split_k_3561_20000.json checks/split_midpoint.json
./guard.sh python3 src/split_audit.py checks/split_k_3561_20000.json
~~~

[PROJECTIVE.md](PROJECTIVE.md) 给出证明。[COMPLETION.md](COMPLETION.md) 给出一般门的定量估计。以下脚本复验常数和含非零交叉块的门，前两项只用整数和分数。

~~~sh
./guard.sh python3 src/completion_support.py
./guard.sh python3 src/refined_constants.py
./guard.sh python3 src/completion_check.py
./guard.sh python3 src/refined_completion.py
~~~

若需追溯投影乘子的构造，从现存的 `checks/split_10_1000.npz` 诊断点建立坐标系。先拟合接触等式，再按核空间缩小自由变量。以下是生成途径。求解器近似输出本身不会使证明通过，只有导出的 JSON 能通过上面的整数检验才算成立。数值基、种子和舍入的改变可生成不同的可行乘子。

~~~sh
./guard.sh python3 src/split_basis.py
./guard.sh python3 src/split_fit.py 1/10 3/20
./guard.sh python3 src/split_refit.py l 1/10
./guard.sh python3 src/split_face_k.py l_1_10 k
./guard.sh python3 src/split_refit.py k 1/6 89/500
./guard.sh python3 src/split_point.py k_1_6
./guard.sh python3 src/split_point.py k_89_500
~~~

## 3. 物理搜索、构建和阳性对照

新副本先准备 `bin`、`tmp`、`logs`、`data`、`checks` 与 `deps`。原始程序的修改均在本槽。若单独复核差异，可在副本中执行 `./guard.sh python3 src/make_patch.py`，将生成的两份 C 文件与清单中的源码比对。该步骤会写入副本的 `src`。编译时各个 bash 脚本会在调用 C 编译器及运行程序时进入守卫。

~~~sh
bash src/build.sh >logs/build.log 2>&1
bash src/test_extra.sh >logs/extra_gen.log 2>&1
bash src/build_vectors.sh >logs/exact_vectors.log 2>&1
bash src/build_cayley.sh
bash src/build_pair.sh
bash src/build_near.sh
bash src/build_surface.sh
./guard.sh python3 src/adversary.py test >logs/joint_test.log 2>&1
./guard.sh python3 src/cayley.py >logs/cayley_test.log 2>&1
~~~

[自检明细](VECTORS.md) 给出了逐坐标的整数独立参照。构建脚本特意运行原始稀疏更新，要求检出错误。额外自检也要求检出人为加回的共轭错误。确认这些预期失败与修正后成功，再运行以下独立批次。四门和退火的 C 程序各自使用 3 个线程，应单独顺序运行。各实、复 Python 批次用同一个三核亲和性集合。

~~~sh
bash src/launch_base.sh >logs/base.log 2>&1
bash src/launch_deep.sh >logs/deep.log 2>&1
bash src/launch_joint.sh joint 40 220 272000 >logs/joint.log 2>&1
bash src/launch_joint.sh dense 200 280 275000 >logs/dense.log 2>&1
bash src/launch_compressed.sh >logs/compressed.log 2>&1
bash src/launch_cayley.sh 0 >logs/cayley_0.log 2>&1
bash src/launch_cayley.sh 1 >logs/cayley_1.log 2>&1
bash src/launch_path.sh 0 >logs/path_R.log 2>&1
bash src/launch_path.sh 1 >logs/path_C.log 2>&1
~~~

各批次的维数、随机种子和步数可在脚本和 [搜索表](checks/search_tables.md) 对照。完成一次新搜索不意味着会逐位重现原浮点文件。归档门才是本次严格检验的输入。

## 4. 完整物理空间和近阈值样本

[full_space.py](src/full_space.py) 接受一个或多个门路径，返回逐样本 JSON。它独立从四个 Bell 投影构造完整算子。带 `_gen_` 的门额外构造稠密矩阵。想强制这一选项可在守卫前设置 `DENSE=1`，只应选用内存允许的维数。下面第一行是 512 维四门核对，第二行是表观超额最大的对称门。

~~~sh
./guard.sh python3 src/full_space.py data/base_gen_24_1_24044.txt
./guard.sh python3 src/full_space.py data/base_cont_14_0_5511.txt
./guard.sh python3 src/exact_near.py test
./guard.sh python3 src/exact_near.py group 0 2
./guard.sh python3 src/exact_near.py group 1 2
./guard.sh python3 src/exact_near.py checks/lift_opposite.npz checks/lift_original.npz
./guard.sh python3 src/exact_four.py
./guard.sh python3 src/exact_four.py audit
~~~

[POLAR_CHECKS.md](POLAR_CHECKS.md) 给出精确酉极因子的构造、误差传递和正定性检查。对已归档样本的精确极因子有严格上界。该断言没有覆盖附近所有酉矩阵。两类置换直接验证排列与列符号，使用解析非严格界。完整物理矩阵电路、浮点 Lanczos 和精确不等式是分别核验的。

## 5. 其他复验和依赖次序

1. [replay.sh](src/replay.sh) 的 `all` 按顺序复验基础结论、相位、两块、比例门和物理抽检。38 条子命令全部正常结束，详见[重放记录](logs/replay_strict.log)。
2. [replay_extended.sh](src/replay_extended.sh) 的 `extra` 处理重合块、秩一负空间、固定门、一般四门及表格汇总等 10 项。其 `sweep` 重做上述 165 个对称极因子的 4 项核验，`saved` 用归档数据重建两份统计表。分别见[扩展记录](logs/replay_extra_strict.log)、[完整极因子复验](logs/replay_sweep_strict.log)和[去重覆盖](logs/replay_saved.log)。统计生成器会写汇总文件，复跑时使用独立副本。
3. [临界系数](SHARP_CURVATURE.md) 所需的三变量重构使用 `src/curvature_tensor.py` 和 `bin/curvature_surface.so`，再用 `src/exact_curvature.py`、`src/edge_radical.py`、`src/exact_edge.py` 验证。每份证明文件有其独立复验命令和明确的适用范围。
4. 每份[相位界](PHASE_BOUND.md)、[偏迹矩](MOMENTS.md)、[传输方差](TRANSMISSION_VARIANCE.md)、[谱条件](LOCALIZERS.md)和[交换子](MIXING.md)都先读指定 JSON 作连续参数的整数正定检验，再用原始物理列核对恒等式。只看有限频率采样点不能得到严格上界。
5. [final_audit.py](src/final_audit.py) 汇总记录、核对样本与精确验算的覆盖关系，并比对报告中的表格和本地链接。这一步检查档案一致性，不能取代各项数学验证。

6. [更新后的 8 项复验](src/replay_updated.sh)重读收紧了输入格式的文件并核对谱界、补全常数与[逐门覆盖表](checks/physical_coverage.tsv)。[日志](logs/replay_updated.log)中 8 项均为 0 退出。单独核对已保存的每行可以使用 `./guard.sh python3 src/coverage_table.py --check`。
7. [联合方差证明](AFFINE.md)末节列出两批整数复验与独立分区检查命令。先检验 17 份 JSON 文件，再核对两个独立的全实轴覆盖。[回执匹配](logs/affine_table_replay.log)直接比对输入摘要、两轮连续区间输出和抽检输出。
8. [分块控制](AXES.md)的数值交叉核对可调用 `./guard.sh python3 src/axis_pinching.py`。只用 Python 标准库的 `./guard.sh python3 src/axes_exact.py` 复验不具共同轴的高斯整数等距门，归一化分母保留为精确整数。

9. [无条件界](PHASE_BOUND.md)第 5 节的两份多频整数文件用 [check_multiphase.sh](src/check_multiphase.sh) 的 `two 1/500000`、`three 1/500000` 两种参数验证，每份先做连续区间判定，再做物理指标核对。另用 `src/multiphase_tamper.py` 按相同参数跑负对照。
10. [投影证明](PROJECTIVE.md)第 7 节使用系数 3561/20000 及两份数据的精确算术平均。复验无需重新拟合。在第 2 节的构造步骤已经建立 `tmp/split_face_k.npz` 的新副本中，若需要再生成，可用 `bash src/split_strict.sh generate`，再用 `./guard.sh python3 src/split_kernel_cmp.py --write` 生成中点。
11. [清单程序](src/check_release.sh)通过[交付范围清单](src/package_roots.txt)明确指定所有文档和数据目录。使用 `./guard.sh bash src/check_release.sh verify` 核对其内部文件。对 Mac 交付目录重新回送至笔记本的副本，另用 `returned` 模式验证全体文件及清单自身相同。该模式还断言回送副本中无清单外的多余文件。最终回执为 `VERIFY.txt`。
