"""Iteration-3 frequency engine: per-background, threshold-agnostic frequency tables.

For every variant a background carries, and for every rule (global AF, group-max AF, fafmax95),
the engine records the frozen status/action and the frequency compared, both as-is and with
leave-self-out (LSO) counts. A candidate set for ANY threshold t is then derived without
re-filtering:

    candidate  <=>  action == retain_as_candidate,  or  action == evaluate and af < t

which is exactly ``equip_rd.frequency.evaluate`` (classification is threshold-independent).
Global AF and group-max AF use the frozen ``classify`` unchanged. fafmax95 follows the same
status ladder; its value is gnomAD's published ``fafmax_faf95_max`` (G2 decision), unset in a
present PASS record meaning faf 0 (gnomAD leaves it unset when AC <= 1 in every faf group).
Under LSO the counts change, so faf is recomputed exactly (``equip_rd.faf``) for every group.

LSO is applied to 1000 Genomes backgrounds only, and never to the spiked causal allele: the
background did not contribute that allele to gnomAD.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from equip_rd import frequency as fq
from equip_rd.faf import faf as exact_faf

RULE_GLOBAL = "global"
RULE_GRPMAX = "grpmax"
RULE_FAF95 = "faf95"
RULES = (RULE_GLOBAL, RULE_GRPMAX, RULE_FAF95)
_STATISTIC = {RULE_GLOBAL: fq.STATISTIC_GLOBAL_AF, RULE_GRPMAX: fq.STATISTIC_GROUP_MAX_AF}


@dataclass(frozen=True)
class Decision:
    status: str
    action: str
    af: float | None


def lso_annotation(a: fq.FrequencyAnnotation, alt_count: int, group: str, alleles: int = 2) -> fq.FrequencyAnnotation:
    """The annotation with one background's genotype removed from the total and its group.

    AF is recomputed from counts (published AFs are rounded). AN <= 0 leaves AF unset, so the
    frozen ladder reports missing evidence, never AF = 0. AC is floored at 0.
    """
    if not a.matched or alt_count == 0:
        return a

    def sub(ac, an):
        if ac is None or an is None:
            return ac, an, None
        ac2, an2 = max(int(ac) - alt_count, 0), int(an) - alleles
        if an2 <= 0:
            return ac2, 0, None
        return ac2, an2, ac2 / an2

    gac, gan, gaf = sub(a.global_ac, a.global_an)
    group_af, group_an, group_ac = dict(a.group_af), dict(a.group_an), dict(a.group_ac)
    if group in group_an:
        ac2, an2, af2 = sub(group_ac.get(group), group_an.get(group))
        group_ac[group], group_an[group], group_af[group] = ac2, an2, af2
    return replace(a, global_ac=gac, global_an=gan, global_af=gaf,
                   group_af=group_af, group_an=group_an, group_ac=group_ac)


def decide(a: fq.FrequencyAnnotation, rule: str, group_policy: fq.GroupMaxPolicy,
           missingness: fq.MissingnessPolicy, *, fafmax: float | None = None,
           faf_groups: tuple[str, ...] = (), faf_ci: float = 0.95, recompute_faf: bool = False) -> Decision:
    if rule in _STATISTIC:
        status, af, _ = fq.classify(a, _STATISTIC[rule], group_policy, missingness)
        return Decision(status, missingness.action_for(status), af)
    if rule != RULE_FAF95:
        raise ValueError(f"unknown rule {rule!r}")
    # Same ladder as the frozen statistics, then the faf value.
    status, af, _ = fq.classify(a, fq.STATISTIC_GLOBAL_AF, group_policy, missingness)
    if status in (fq.STATUS_SITE_ABSENT, fq.STATUS_PRESENT_FILTERED, fq.STATUS_PRESENT_AC_ZERO):
        return Decision(status, missingness.action_for(status), af)
    if recompute_faf:
        vals = [float(exact_faf(a.group_ac.get(g) or 0, a.group_an.get(g) or 0, faf_ci)) for g in faf_groups]
        value = max(vals) if vals else 0.0
    else:
        value = 0.0 if fafmax is None else float(fafmax)
    return Decision(fq.STATUS_PRESENT, missingness.action_for(fq.STATUS_PRESENT), value)


def is_candidate(action: np.ndarray, af: np.ndarray, threshold: float) -> np.ndarray:
    """Vectorised ``evaluate``: retain, or evaluate with af < threshold (af NaN never passes)."""
    action = np.asarray(action)
    af = np.asarray(af, dtype=float)
    with np.errstate(invalid="ignore"):
        return (action == fq.ACTION_RETAIN) | ((action == fq.ACTION_EVALUATE) & (af < threshold))
