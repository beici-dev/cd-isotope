# cd-isotope

[![CI](https://github.com/beici-dev/cd-isotope/actions/workflows/ci.yml/badge.svg)](https://github.com/beici-dev/cd-isotope/actions/workflows/ci.yml)

Cd 双稀释剂约简的最小实现：指数律分馏、样品-稀释剂混合、三参数反演，以及可复现的合成数据测试。

## 为什么

Cd 同位素（8 个稳定同位素，106–116）是课题组方向之一，而公开可用的约简代码极少。这个包的定位和 `beici-dev` 的其它工具一致：**每个数字都可检验**——

- 正向模型（已知参数 → 可观测比值）与反演（比值 → 参数）用同一套公式；
- 测试用正向生成的合成数据反演，必须精确恢复已知的 `(p, beta, gamma)`；
- README 写明不做什么。

## 方法

记号：同位素质量 `m_i`，参考同位素 `ref`（默认 110）。

- **分馏（指数律）**：`R_i = R_i0 · (m_i / m_ref)^β`
- **样品**：`N_i = N_i^ref · (m_i / m_ref)^γ`（`γ` 是样品自身的天然分馏）
- **混合**：`M_i = p·N_i + (1−p)·S_i`（`p` 为样品摩尔分数，`S` 为稀释剂）
- **测量**：`R_i = (M_i / M_ref) · (m_i / m_ref)^β`

未知量为 `p`、`β`、`γ`，用全部可测比值的**相对残差**做最小二乘（高斯-牛顿 + 数值雅可比）。至少需要 3 个比值。

报告值：`δ^{i/ref}Cd = ((m_i/m_ref)^γ − 1) × 1000`（‰，与参考物质组成无关）。

## 用法

```python
from cd_isotope import delta, forward, invert, monte_carlo

# 正向：已知真实参数，生成无噪声比值
measured = forward(p=0.35, beta=-1.4, gamma=0.9)

# 反演
sol = invert(measured)
print(sol.p, sol.beta, sol.gamma)     # 恢复 0.35 -1.4 0.9
print(delta(sol.gamma, 114))          # δ114/110Cd，‰

# 不确定度（蒙特卡洛，按比值 1σ 扰动）
mc = monte_carlo(measured, sigma={i: 0.0005 for i in measured}, n=200, seed=0)
print(mc["gamma_p16"], mc["gamma_p50"], mc["gamma_p84"])
```

## 接口

| 名称 | 作用 |
| --- | --- |
| `forward(...)` | 正向模型：参数 → 比值 |
| `invert(...)` | 反演：比值 → `Solution(p, beta, gamma, rms)` |
| `delta(gamma, i, ref)` | δ 值（‰） |
| `monte_carlo(...)` | 不确定度传播 |
| `fractionate / mix / ratios` | 分步操作 |
| `NATURAL_CD / SPIKE_111_113 / MASSES` | 默认常量（可替换） |

## 测试

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

覆盖：分馏往返、混合端点、27 组 `(p, β, γ)` 网格的精确恢复、δ 与比值的一致性、蒙特卡洛的可复现性。

## 范围与非目标

- **不标定稀释剂**：真实稀释剂成分必须由标定确定，`SPIKE_111_113` 只是示例。
- **不做仪器校正**：质量歧视之外的效应（柱化学、干扰、空白）不在此范围。
- **不是 LIMS**：样品登记与链式保管属于 `lims-lite`。
- 参考物质组成可配置：社区常用的 Cd 标准溶液与 IUPAC 天然丰度并不相同，`NATURAL_CD` 只作默认示例。

## 与 beici-core 的关系

后续版本会把 `Measurement` / `Provenance`（`beici-core`）接进来，让每次约简的结果携带仪器、标准物质、校准批次与提交哈希。

## 数据与隐私

本仓库不含任何真实样品数据、坐标或未发表结果；测试全部是合成数据。组内数据默认私有。

## 许可

代码 MIT。数据与文字 CC-BY-4.0。
