# Reviewer quick start / 评审快速上手

## Request / 需求

在债券（`BONDS`）、股票（`STOCKS`）和房地产投资信托（`REIT`）之间配置资金。组合必须满仓、只做多，预期收益率至少达到 5.5%。求满足这些条件且方差最小的持仓权重。

Allocate a fully invested, long-only portfolio of bonds (`BONDS`), stocks
(`STOCKS`), and real estate investment trusts (`REIT`). Find the weights that
minimize variance while meeting a 5.5% minimum expected return.

## Inputs / 输入

- [`problem.qps`](problem.qps) 保存这道二次规划。收益率用百分点，协方差用百分点平方。数据为本示例构造。
  This QPS file encodes the synthetic problem. Returns are in percentage points
  and covariances are in squared percentage points.
- [`request.txt`](request.txt) 保存传给 CLI 的完整参数。两个验收脚本都读取这一行。
  This one-line file contains the CLI arguments used by both scripts.

The weights `w` follow the asset order above. / `w` 按上文资产顺序排列。

```text
minimize    wᵀΣw
subject to  w₁ + w₂ + w₃ = 1
            2w₁ + 5w₂ + 8w₃ ≥ 5.5
            w₁, w₂, w₃ ≥ 0

    [ 4  1   1 ]
Σ = [ 1  9   2 ]
    [ 1  2  16 ]
```

## Run / 运行

复现示例只需安装 MoonBit。本示例使用 `moon 0.1.20261207` 验证，可运行 `moon version` 查看版本。新装的 MoonBit 先运行一次 `moon update` 获取包索引。[MoonBit 安装页面](https://www.moonbitlang.com/download)

Install MoonBit to run the example. It was verified with `moon 0.1.20261207`.
Check your version with `moon version`. On a new installation, run `moon update`
once to fetch the package index. [MoonBit installation](https://www.moonbitlang.com/download)

从仓库根目录运行对应脚本。 / Run the script for your shell from the repository root.

```bash
bash examples/quickstart/run.sh
```

```powershell
.\examples\quickstart\run.ps1
```

两个脚本执行同一条命令。也可从仓库根目录直接执行以查看求解器输出。
Both scripts run the same command. Run it directly from the repository root to
see the solver output.

```text
moon run cmd/main -- examples/quickstart/problem.qps --polish --eps 1e-6 --show-x
```

## Expected result / 预期结果

状态为 `solved`，迭代 75 次，目标值为 `4.92874e+00` 平方百分点。三个权重依次约为 22.46%、38.41%、39.13%。脚本将两边的 CRLF 换行统一成 LF，再逐字比较完整标准输出。输出一致时打印 `OK: output matches expected_output.txt` 并以状态码 0 退出。完整输出见 [`expected_output.txt`](expected_output.txt)。

Expect `solved` in 75 iterations, an objective of `4.92874e+00` squared
percentage points, and weights of about 22.46%, 38.41%, and 39.13% in asset order.
The scripts normalize CRLF to LF on both sides before comparing the full
standard output. On a match, they print `OK: output matches expected_output.txt`
and exit with status 0.
[Full expected output](expected_output.txt).
