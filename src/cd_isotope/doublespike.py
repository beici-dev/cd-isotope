"""双稀释剂：混合、正向测量与反演。

模型
----
- 样品真实组成  N_i = N_i^ref * (m_i / m_ref) ** gamma
- 与稀释剂混合  M_i = p * N_i + (1 - p) * S_i        （p 为样品摩尔分数）
- 仪器分馏      R_i = (M_i / M_ref) * (m_i / m_ref) ** beta

未知量：p、beta、gamma。用全部可测比值做相对残差的最小二乘。
稀释剂标定、标准物质组成不在本模块范围内。
"""
from __future__ import annotations

import math
import random
from dataclasses import dataclass

from .constants import MASSES, NATURAL_CD, REFERENCE_ISOTOPE, SPIKE_111_113
from .law import fractionate, normalise, ratios


@dataclass
class Solution:
    """一次反演的解。"""

    p: float        # 样品在混合物中的摩尔分数
    beta: float     # 仪器分馏指数
    gamma: float    # 样品的天然分馏指数
    rms: float      # 相对残差的均方根
    iterations: int = 0


def mix(sample: dict[int, float], spike: dict[int, float], p: float) -> dict[int, float]:
    """按摩尔分数 p 混合样品与稀释剂。"""
    if not 0.0 < p < 1.0:
        raise ValueError("p 必须在 (0, 1) 内")
    return normalise({i: p * sample[i] + (1 - p) * spike[i] for i in sample})


def forward(sample: dict[int, float] | None = None,
            spike: dict[int, float] | None = None,
            p: float = 0.5, beta: float = 0.0, gamma: float = 0.0,
            ref: int = REFERENCE_ISOTOPE) -> dict[int, float]:
    """给定真实参数，生成可观测的同位素比值（无噪声）。"""
    sample = NATURAL_CD if sample is None else sample
    spike = SPIKE_111_113 if spike is None else spike
    true_sample = fractionate(sample, gamma, ref)
    mixture = mix(true_sample, spike, p)
    measured = fractionate(mixture, beta, ref)
    return ratios(measured, ref)


def _residuals(x: list[float], measured: dict[int, float],
               sample: dict[int, float], spike: dict[int, float],
               ref: int, isotopes: list[int]) -> list[float]:
    p, beta, gamma = x
    pred = forward(sample, spike, p, beta, gamma, ref)
    # 相对残差：不同量级的比值权重相近
    out = []
    for i in isotopes:
        v = measured[i]
        if v <= 0:
            raise ValueError(f"同位素比值 {i} 必须为正，实际为 {v}")
        out.append((pred[i] - v) / v)
    return out


def _jacobian(f, x: list[float], h: float = 1e-6) -> list[list[float]]:
    base = f(x)
    cols = []
    for k in range(len(x)):
        xp = list(x)
        xp[k] += h
        fp = f(xp)
        cols.append([(fp[r] - base[r]) / h for r in range(len(base))])
    return cols  # cols[k][r] = d r_r / d x_k


def _solve_linear(A: list[list[float]], b: list[float]) -> list[float]:
    """小矩阵的高斯消元。"""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-30:
            raise ValueError("矩阵奇异：参数不可辨识")
        M[col], M[piv] = M[piv], M[col]
        for r in range(col + 1, n):
            f = M[r][col] / M[col][col]
            for c in range(col, n + 1):
                M[r][c] -= f * M[col][c]
    x = [0.0] * n
    for r in reversed(range(n)):
        x[r] = (M[r][n] - sum(M[r][c] * x[c] for c in range(r + 1, n))) / M[r][r]
    return x


def invert(measured: dict[int, float],
           sample: dict[int, float] | None = None,
           spike: dict[int, float] | None = None,
           ref: int = REFERENCE_ISOTOPE,
           isotopes: list[int] | None = None,
           x0: tuple[float, float, float] = (0.5, 0.0, 0.0),
           max_iter: int = 200, tol: float = 1e-14) -> Solution:
    """从测得的比值反演 (p, beta, gamma)。

    至少需要 3 个可测比值；默认使用全部。
    """
    sample = NATURAL_CD if sample is None else sample
    spike = SPIKE_111_113 if spike is None else spike
    if not (0.0 < x0[0] < 1.0):
        raise ValueError("初值 x0[0] (p) 必须在 (0, 1) 内")
    if max_iter < 1 or tol <= 0:
        raise ValueError("max_iter 必须 ≥ 1，tol 必须为正")
    if isotopes is None:
        isotopes = sorted(i for i in measured if i != ref and i in MASSES)
    if len(isotopes) < 3:
        raise ValueError("至少需要 3 个可测比值")
    missing = set(isotopes) - set(measured)
    if missing or ref in isotopes:
        raise ValueError(f"所选同位素比值缺失或包含参考同位素：{sorted(missing)}")

    def f(x: list[float]) -> list[float]:
        return _residuals(x, measured, sample, spike, ref, isotopes)

    x = list(x0)
    it = 0
    for it in range(1, max_iter + 1):
        r = f(x)
        J = _jacobian(f, x)
        m = len(r)
        A = [[sum(J[a][k] * J[b][k] for k in range(m)) for b in range(3)] for a in range(3)]
        g = [-sum(J[a][k] * r[k] for k in range(m)) for a in range(3)]
        dx = _solve_linear(A, g)

        step = 1.0
        while step > 1e-6:
            if 0.0 < x[0] + step * dx[0] < 1.0:
                break
            step /= 2
        x = [x[i] + step * dx[i] for i in range(3)]

        if max(abs(step * d) for d in dx) < tol:
            break

    r = f(x)
    rms = math.sqrt(sum(v * v for v in r) / len(r))
    return Solution(p=x[0], beta=x[1], gamma=x[2], rms=rms, iterations=it)


def delta(gamma: float, isotope: int, ref: int = REFERENCE_ISOTOPE,
          per_mil: bool = True) -> float:
    """δ^{i/ref}Cd（‰）。指数律下它与参考物质组成无关。"""
    if isotope not in MASSES or ref not in MASSES:
        raise KeyError(f"未知质量数：{isotope} / {ref}")
    factor = (MASSES[isotope] / MASSES[ref]) ** gamma
    return (factor - 1.0) * (1000.0 if per_mil else 1.0)


def _percentile(sorted_values: list[float], q: float) -> float:
    if not sorted_values:
        return float("nan")
    k = (len(sorted_values) - 1) * q
    lo, hi = math.floor(k), math.ceil(k)
    if lo == hi:
        return sorted_values[lo]
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (k - lo)


def monte_carlo(measured: dict[int, float], sigma: dict[int, float],
                n: int = 200, seed: int = 0,
                sample: dict[int, float] | None = None,
                spike: dict[int, float] | None = None,
                ref: int = REFERENCE_ISOTOPE) -> dict[str, float]:
    """按测量不确定度扰动，重复反演，返回 gamma 的分位数。"""
    if n < 1:
        raise ValueError("n 必须 ≥ 1")
    bad = {i: s for i, s in sigma.items() if s < 0 or not math.isfinite(s)}
    if bad:
        raise ValueError(f"sigma 必须为非负有限数：{bad}")
    rng = random.Random(seed)
    gammas: list[float] = []
    for _ in range(n):
        perturbed = {i: v + rng.gauss(0.0, sigma.get(i, 0.0)) for i, v in measured.items()}
        try:
            sol = invert(perturbed, sample=sample, spike=spike, ref=ref)
        except (ValueError, KeyError, ZeroDivisionError):
            continue
        gammas.append(sol.gamma)
    gammas.sort()
    return {
        "n": float(len(gammas)),
        "gamma_p16": _percentile(gammas, 0.16),
        "gamma_p50": _percentile(gammas, 0.50),
        "gamma_p84": _percentile(gammas, 0.84),
    }
