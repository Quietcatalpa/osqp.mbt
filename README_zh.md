# osqp.mbt

[English](README.md) · [评审任务](examples/quickstart/REQUEST.md) · [更新记录](CHANGELOG.md)

用纯 MoonBit 求解稀疏凸二次规划。内核移植自 OSQP，支持热启动、原位更新、不可行性证书和解的精修。仓库名为 osqp.mbt，包名为 Quietcatalpa/osqp。

## 评审快速上手

从 QPS 文件读取一个含债券、股票和房地产投资信托的三资产配置问题。检查求解状态、迭代次数、原始与对偶残差，以及权重之和。

安装 [MoonBit](https://www.moonbitlang.com/download)（用 `moon version --all` 检查，编译器至少为 `moonc v1.0.0-rc1`，rc2 和 rc3 均已测试），下载[仓库源码](https://github.com/Quietcatalpa/osqp.mbt)，进入包含 `moon.mod` 的根目录。按所用终端选一组命令运行，首次运行需要联网。`moon update` 获取包索引，装好 MoonBit 后运行一次即可。

```bash
moon update
bash examples/quickstart/run.sh
```

```powershell
moon update
.\examples\quickstart\run.ps1
```

脚本把 [request.txt](examples/quickstart/request.txt) 中的参数传给命令行程序，统一换行符后，逐字比较[预期输出](examples/quickstart/expected_output.txt)。成功时显示 `OK: output matches expected_output.txt`。要查看原始结果，直接运行下方命令。

```bash
moon run cmd/main -- examples/quickstart/problem.qps --polish --eps 1e-6 --show-x
```

运行 75 次迭代后状态为 `solved`，三项权重之和约为 1。目标值对应输入文件定义的优化目标。

```text
problem     REVIEW_PORTFOLIO (3 variables, 2 constraints)
status      solved
iterations  75 (rho updated 1 times, polished)
objective   4.92874e+00
residuals   primal 6.28888e-16, dual 5.02430e-15
  BONDS = 0.22463768115942023
  STOCKS = 0.38405797101449274
  REIT = 0.3913043478260869
```

### 换一个输入，复核结果

独立复算权重之和、收益和方差。把收益下限提高到 6.5% 后，最低方差应上升。提高到 9% 后，求解器应报告不可行，且不显示资产权重。

安装 MoonBit、Python 3.9 以上及 Node.js 22 以上后，在仓库根目录运行以下命令。无需安装 pip 或 npm 包。

```bash
python scripts/review.py
```

出现三行 `PASS` 表示评审样例、命令行退出状态和浏览器计算入口均通过检查。程序会重新构建 [MoonBit 浏览器入口](examples/browser/browser.mbt)，再用[独立断言](scripts/review.mjs)验证结果。完整测试的运行方法见下文。无效请求打印 `error:` 并以状态码 2 退出，帮助及正常请求返回 0。求解完成后还要看求解状态，退出码为 0 也可能表示模型不可行。

## 作为依赖安装

在自己的 MoonBit 项目根目录运行 `moon add Quietcatalpa/osqp`。对应的已发布版本为 `0.1.3`，评审脚本请在仓库源码中运行。离线使用时，在 `moon.mod` 的 `import` 中声明 `"Quietcatalpa/osqp@0.1.3"`，并在 `moon.work` 中列出当前项目、仓库和已缓存的 x 模块路径，详见[本地工作区配置](README.md#use-a-local-checkout)。

将下列依赖合并到 `cmd/main/moon.pkg`。

```moonbit
import {
  "Quietcatalpa/osqp" @osqp,
  "Quietcatalpa/osqp/csc" @csc,
}

pkgtype(kind: "executable")
```

### 最小示例

将下面的程序保存到 `cmd/main/main.mbt`，在自己的项目根目录运行 `moon run cmd/main`。

```moonbit
///|
fn main {
  try {
    let p = @csc.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]]).triu()
    let a = @csc.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
    let solver = @osqp.Solver::setup(p, [1.0, 1.0], a, [1.0, 0.0, 0.0], [
      1.0, 0.7, 0.7,
    ])
    solver.solve()
    if solver.info.status is (Solved | SolvedInaccurate) {
      let x = solver.solution.x
      println(
        "\{solver.info.status.message()} after \{solver.info.iter} iterations, objective \{solver.info.obj_val}",
      )
      println("x = \{x[0]}, \{x[1]}")
    } else {
      println(solver.info.status.message())
    }
  } catch {
    error => println("error: \{error}")
  }
}
```

运行结果如下。

```text
solved after 25 iterations, objective 1.8796620463400857
x = 0.30137570387082474, 0.6983956863817343
```


## 建模与求解

目标函数为 ½xᵀPx + qᵀx，约束为 l ≤ Ax ≤ u。P 应为对称半正定矩阵，传给求解器时只存上三角。上下界相等表示等式约束，单侧开放时使用 `-@osqp.infty` 或 `@osqp.infty`。

| 步骤 | 接口与注意事项 |
|---|---|
| 构造矩阵 | `CscMatrix::from_dense` 跳过零元素。`from_triplets` 排序行索引并合并重复坐标 |
| 初始化 | `Solver::setup(p, q, a, l, u)` 复制输入，准备缩放并分解 KKT 矩阵 |
| 读取结果 | `solve()` 完成后先看 `info.status`，再按状态读取 `solution.x`、`solution.y` 或不可行性证书 |
| 重复求解 | 默认沿用上一次迭代点。`warm_start` 接收原始单位的 x 或 y，`cold_start` 清零。若要保留旧解，请先复制 |
| 修改参数 | `update_data_vec` 修改 q、l、u。`update_data_mat` 修改 P 或 A 的已有存储值，局部更新索引从 0 开始，对应 CSC 值数组的位置 |
| 跟踪迭代 | 初始化前设置 `settings.record_history = true`，从 `info.iteration_history` 查看最近一次求解过程 |

P、A 的存储值、q 和热启动向量必须有限。验证失败时，`InvalidData` 标明出错位置，求解器不会因为这些无效值而改写状态。上下界允许无穷，不能为 NaN。设置错误由 `InvalidSettings` 报告。本模块的错误都能直接打印原因，写 `"\{error}"` 即可，例如 `l[0] = 1 > u[0] = 0`。若矩阵更新后重新分解失败，须重新检查问题并初始化求解器。不可行或迭代到达上限时请查看状态，不能把最后一次迭代直接当作最优解。

### 命令行与应用示例

读取自由格式 MPS 的 QPS 文件，支持 `QUADOBJ` 和 `QMATRIX`。`--eps` 同时设置绝对和相对容差，`--polish` 启用精修，`--show-x` 在求解成功或达到迭代上限时输出当前向量。达到上限时，该向量不保证满足约束。

```bash
moon run cmd/main -- testdata/maros_meszaros/HS52.QPS --polish --eps 1e-6
moon run examples/frontier
moon run examples/tracking
moon run examples/lasso
moon run examples/svm
moon run examples/mpc
```

HS52 的目标值应接近 5.32664756。后五条命令依次演示均值–方差有效前沿、带换手约束的指数跟踪、Lasso 回归、线性软间隔支持向量机和一维小车模型预测控制。详见[接口声明](pkg.generated.mbti)和[更新及热启动代码](README.md#updating-data-and-warm-starting)。

## 算法与验证

求解器用 ADMM 迭代，结合 Ruiz 缩放、自适应 ρ、AMD 排序和 QDLDL 稀疏分解。求解过程中反复使用已有的分解结果。改变代价向量和改变矩阵数值所需的工作不同，后者可能触发重新分解。

完整测试共 464 项，CI 在 wasm-gc、js、wasm、native 四个后端上各跑一遍。Windows 和 ARM 架构的 Linux（含 native）上也会跑评审脚本和测试。常规测试直接使用仓库内的参照数据，无须安装 Python。在源码根目录运行以下检查。

```bash
moon fmt --check
moon check --deny-warn
moon build
moon test --target wasm-gc
moon test --target js
moon test --target wasm
```

216 个固定种子的随机问题共进行 396 次求解。对照 OSQP 1.1.3，逐位检查迭代次数、状态、残差、目标值、解向量及证书等结果。比较前统一处理参照实现的缺失值哨兵。另用 7 个 Maros–Mészáros 问题核对公开的最优值，详见[结果表](README.md#marosmészáros-results)与[数据来源](testdata/golden/SOURCE.md)。

固定的测试数据不能说明移植没有照着数据调整。下面的脚本可用任意种子现场生成新问题，分别交给本移植和 C 原版求解，再比较全部结果的 64 位表示。每个问题求解三次，依次在初始化后、修改 q、l、u 后以及修改 P、A 后。问题最多 220 个变量，包括线性规划、不可行、无界、量级相差八个数量级和带重复行、空行空列的情形，求解器设置也随机抽取。种子 1 到 9 各取 400 个问题，共 10800 次求解，结果全部一致。CI 每次提交都会在 Linux 上重复下面的命令。

```bash
python -m pip install -r tools/requirements.txt
python tools/fuzz_osqp.py --seed 1 --target js
```

## 性能

准备[指定 Python 依赖](tools/requirements.txt)，在源码根目录运行 `python tools/bench_solver.py`。作者的 Windows 笔记本使用 Moon 0.1.20261207、Node 24.15.0、Python 3.13、OSQP 1.1.3、NumPy 2.2.6 和 SciPy 1.15.3。两种 MoonBit 后端均用 release 构建。

下表为每次冷启动求解的微秒数。每批 128 个已初始化的独立实例，预热 4 批后取 11 批的中位数。计时包括已开启的精修和 Python 调用 C 的开销，排除编译、初始化、文件读取、解析与结果核验。约束数包含变量边界转换出的行。

| Problem | Variables | Constraints | Status | Iterations | wasm-gc (&micro;s) | JS (&micro;s) | C OSQP 1.1.3 (&micro;s) |
|---|---:|---:|---|---:|---:|---:|---:|
| random_qp_5x8 | 5 | 8 | solved | 100 | 28.85 | 73.15 | 24.66 |
| random_qp_10x15 | 10 | 15 | primal infeasible | 75 | 45.14 | 108.23 | 33.78 |
| random_qp_30x40 | 30 | 40 | solved | 75 | 191.81 | 413.91 | 119.05 |
| random_qp_60x90 | 60 | 90 | solved | 200 | 1478.77 | 2976.22 | 923.69 |
| random_qp_tight_eps | 40 | 60 | solved | 150 | 566.99 | 1207.48 | 340.32 |
| portfolio_40_assets | 46 | 47 | solved | 75 | 156.75 | 349.15 | 80.91 |
| HS21 | 2 | 3 | solved | 75 | 10.81 | 29.15 | 19.98 |
| HS268 | 5 | 10 | solved | 250 | 87.30 | 206.53 | 86.43 |
| HS35 | 3 | 4 | solved | 50 | 9.35 | 28.43 | 15.94 |
| HS35MOD | 3 | 4 | solved | 50 | 9.40 | 26.60 | 15.65 |
| HS51 | 5 | 8 | solved | 50 | 16.45 | 42.35 | 20.14 |
| HS52 | 5 | 8 | solved | 50 | 15.67 | 42.12 | 23.36 |
| QPTEST | 2 | 4 | solved | 75 | 5.88 | 32.13 | 17.69 |

这次测量中，wasm-gc 在 6 个小型标准问题上快于 C 绑定，在 5 个随机问题和组合优化示例上用时更长。JS 在本次所有问题上均慢于 C 绑定。短任务易受调用开销和机器负载影响，建议用实际问题复测。

## 限制与参考

仅处理连续凸问题。当前直接分解法需要将 KKT 因子保存在内存，采用单线程执行。暂不提供整数规划、GPU、共轭梯度后端、按运行时间自适应调整 ρ 或代码生成。若 C 库启用融合乘加，末位舍入可能变化。

mooncakes 上另有几个优化包，取向不同。`niceworkkiimm-ai/moon_osqp` 和 `NingMeiWang/moonqp` 独立实现了同一种 ADMM 方法，并增加了非线性 SQP、建模层或现成的应用模型。`moonbitstack/moonopt` 汇集多类优化算法，`Freon793/moonopt` 求解线性和整数规划。本项目逐句移植 OSQP 原版，同样的输入得到与 OSQP 1.1.3 逐位相同的结果，连迭代次数也一致，因此可以直接与 Python、R 或 C 的结果互相核对，OSQP 的文档和调参经验同样适用。

核心参考 Stellato 等（2020）的 OSQP 论文，详见[文献和实现来源](README.md#references)。项目使用 [Apache-2.0](LICENSE)。

## 第三方代码与数据

| 项目 | 许可证 | 用途 | 本仓库中的声明 |
|---|---|---|---|
| [OSQP v1.0.0](https://github.com/osqp/osqp/tree/v1.0.0)、[OSQP Python 1.1.3](https://pypi.org/project/osqp/1.1.3/) | [Apache-2.0](https://github.com/osqp/osqp/blob/v1.0.0/LICENSE) | 移植：求解器、缩放、KKT 系统、精修、数据更新和输入检查。C 版求解器还用来生成参照结果 | [NOTICE](NOTICE)、[LICENSE](LICENSE) |
| [QDLDL v0.1.8](https://github.com/osqp/qdldl/tree/v0.1.8) | [Apache-2.0](https://github.com/osqp/qdldl/blob/v0.1.8/LICENSE) | 移植：`qdldl/` | [NOTICE](NOTICE)、[LICENSE](LICENSE) |
| [AMD (SuiteSparse)](https://github.com/DrTimothyAldenDavis/SuiteSparse) | BSD-3-Clause | 移植：`amd/` | [全文](THIRD_PARTY_LICENSES/AMD-BSD-3-Clause.txt) |
| [GTSAM example data](https://github.com/borglab/gtsam/tree/develop/examples/Data) | BSD-3-Clause | `testdata/maros_meszaros/` 中的 7 个 QPS 文件，未改动 | [全文](testdata/maros_meszaros/LICENSE.BSD)、[来源与最优值](testdata/maros_meszaros/SOURCE.md) |
| [NumPy 2.2.6](https://github.com/numpy/numpy/tree/v2.2.6)、[SciPy 1.15.3](https://github.com/scipy/scipy/tree/v1.15.3) | BSD-3-Clause | 生成合成数据、独立核对，仓库不附带其代码 | [说明](THIRD_PARTY_LICENSES/Python-Verification-Tools.md) |
| [MoonBit core](https://github.com/moonbitlang/core)、[`moonbitlang/x` 0.5.10](https://mooncakes.io/docs/moonbitlang/x) | [Apache-2.0](https://github.com/moonbitlang/core/blob/main/LICENSE) | 运行时依赖 | – |
