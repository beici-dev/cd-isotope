"""cd-isotope：Cd 双稀释剂约简的最小实现。"""
from .constants import MASSES, NATURAL_CD, REFERENCE_ISOTOPE, SPIKE_111_113
from .doublespike import Solution, delta, forward, invert, mix, monte_carlo
from .law import fractionate, normalise, ratios

__all__ = [
    "MASSES", "NATURAL_CD", "SPIKE_111_113", "REFERENCE_ISOTOPE",
    "Solution", "mix", "forward", "invert", "delta", "monte_carlo",
    "fractionate", "normalise", "ratios",
]
__version__ = "0.1.0"
