"""质量相关分馏：指数律。

    R_i = R_i0 * (m_i / m_ref) ** beta
"""
from __future__ import annotations

from .constants import MASSES


def normalise(comp: dict[int, float]) -> dict[int, float]:
    """把同位素组成归一化到总和为 1。"""
    total = sum(comp.values())
    if total <= 0:
        raise ValueError("同位素组成总和必须为正")
    return {i: v / total for i, v in comp.items()}


def fractionate(comp: dict[int, float], exponent: float, ref: int) -> dict[int, float]:
    """按指数律分馏一个组成，返回归一化后的新组成。"""
    if ref not in comp:
        raise KeyError(f"参考同位素 {ref} 不在组成里")
    m_ref = MASSES[ref]
    out = {i: v * (MASSES[i] / m_ref) ** exponent for i, v in comp.items()}
    return normalise(out)


def ratios(comp: dict[int, float], ref: int) -> dict[int, float]:
    """转成相对参考同位素的比值。"""
    if ref not in comp:
        raise KeyError(f"参考同位素 {ref} 不在组成里")
    base = comp[ref]
    return {i: v / base for i, v in comp.items() if i != ref}
