"""Filtering allele frequency (faf95), Whiffin et al. 2017.

faf is the highest true allele frequency for which the observed allele count is still in the
upper ``1 - ci`` tail of a Poisson draw: the AF whose lambda = AF * AN satisfies
P(X <= AC - 1; lambda) = ci. With the upper regularised incomplete gamma Q, P(X <= k; lambda) =
Q(k + 1, lambda), so lambda* = Q^-1(AC, ci) and faf = lambda* / AN. AC <= 1 or AN == 0 gives 0,
as in Hail's ``filtering_allele_frequency``.

This is the exact, continuous value. gnomAD v4.1's published faf values sit at or slightly below
it for large AN (median ratio 0.94 on a chr21 check), so for full-reference conditions the
pipeline uses gnomAD's published ``fafmax_faf95_max``. This function is used only where gnomAD
publishes no faf (downsampled or perturbed references) — see docs/iteration3/decisions.md (G2).
"""

from __future__ import annotations

import numpy as np
from scipy.special import gammainccinv


def faf(ac, an, ci: float = 0.95) -> np.ndarray:
    ac = np.asarray(ac, dtype=float)
    an = np.asarray(an, dtype=float)
    ac, an = np.broadcast_arrays(ac, an)
    out = np.zeros(ac.shape, dtype=float)
    ok = (ac > 1) & (an > 0)
    out[ok] = gammainccinv(ac[ok], ci) / an[ok]
    return out


def fafmax(ac_by_group: dict[str, np.ndarray], an_by_group: dict[str, np.ndarray], groups: list[str],
           ci: float = 0.95) -> tuple[np.ndarray, np.ndarray]:
    """Maximum faf over ``groups`` and the group attaining it ('' where all are 0)."""
    stack = np.vstack([faf(ac_by_group[g], an_by_group[g], ci) for g in groups])
    idx = stack.argmax(axis=0)
    best = stack.max(axis=0)
    names = np.array(groups, dtype=object)[idx]
    names[best == 0] = ""
    return best, names
