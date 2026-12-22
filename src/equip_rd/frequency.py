"""Group-max allele frequency and the explicit missing-frequency policy.

This module is the scientific core of the frequency-filtering comparison that
Layer 1 will run. It is deliberately pure: it takes the frequency fields that
were looked up for one variant, plus policy objects built from
``configs/poc.yaml``, and returns a decision together with an explicit status.

Two rules are non-negotiable and are enforced here rather than in a pipeline
script:

1. A missing allele frequency is never silently read as ``AF = 0``. Absence of
   evidence and evidence of absence get different statuses and may get
   different actions.
2. A genetic-ancestry group contributes to ``group_max_af`` only if that group
   actually reports a frequency for the variant, backed by a positive allele
   number. ``AN = 0`` means "not observed in this group", not "frequency 0".
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Mapping

# Frequency statistics that a filtering configuration may use.
STATISTIC_GLOBAL_AF = "global_af"
STATISTIC_GROUP_MAX_AF = "group_max_af"
STATISTICS = (STATISTIC_GLOBAL_AF, STATISTIC_GROUP_MAX_AF)

# Missing-frequency statuses. Kept as module constants so that pipeline output
# columns and tests cannot drift from the policy in configs/poc.yaml.
STATUS_PRESENT = "present"
STATUS_PRESENT_AC_ZERO = "present_ac_zero"
STATUS_SITE_ABSENT = "site_absent"
STATUS_PRESENT_FILTERED = "present_filtered"
STATUS_MISSING_GLOBAL_AF = "missing_global_af"
STATUS_PARTIAL_GROUP_AF = "partial_group_af"
STATUS_NO_GROUP_AF = "no_group_af"

ALL_STATUSES = (
    STATUS_PRESENT,
    STATUS_PRESENT_AC_ZERO,
    STATUS_SITE_ABSENT,
    STATUS_PRESENT_FILTERED,
    STATUS_MISSING_GLOBAL_AF,
    STATUS_PARTIAL_GROUP_AF,
    STATUS_NO_GROUP_AF,
)

ACTION_EVALUATE = "evaluate"
ACTION_RETAIN = "retain_as_candidate"
ACTION_EXCLUDE = "exclude"
ACTIONS = (ACTION_EVALUATE, ACTION_RETAIN, ACTION_EXCLUDE)


class PolicyError(ValueError):
    """Raised when the configured policy is incomplete or inconsistent."""


@dataclass(frozen=True)
class GroupMaxPolicy:
    """Which gnomAD genetic-ancestry groups define ``group_max_af``."""

    included_groups: tuple[str, ...]
    excluded_groups: tuple[str, ...] = ()
    require_positive_an: bool = True
    min_group_an: int | None = None

    def __post_init__(self) -> None:
        if not self.included_groups:
            raise PolicyError("group_max.included_groups must not be empty")
        overlap = set(self.included_groups) & set(self.excluded_groups)
        if overlap:
            raise PolicyError(f"groups listed as both included and excluded: {sorted(overlap)}")
        if self.min_group_an is not None and self.min_group_an < 0:
            raise PolicyError("group_max.min_group_an must be non-negative")

    @classmethod
    def from_config(cls, poc_config: Mapping[str, Any]) -> "GroupMaxPolicy":
        block = poc_config["frequency"]["group_max"]
        dataset = poc_config["frequency"].get("dataset", "exomes")
        excluded_key = (
            "joint_dataset_excluded_groups" if dataset == "joint" else "excluded_groups"
        )
        return cls(
            included_groups=tuple(block["included_groups"]),
            excluded_groups=tuple(block.get(excluded_key, block.get("excluded_groups", []))),
            require_positive_an=bool(
                poc_config["frequency"]["missingness"].get("group_requires_positive_an", True)
            ),
            min_group_an=block.get("min_group_an"),
        )


@dataclass(frozen=True)
class MissingnessPolicy:
    """What to do with each missing-frequency status."""

    actions: Mapping[str, str]
    use_filtered_records: bool = False
    treat_absent_as_af_zero: bool = False
    policy_id: str = "explicit_missing_v1"
    role: str = "primary"

    def __post_init__(self) -> None:
        if self.treat_absent_as_af_zero:
            raise PolicyError(
                "treat_absent_as_af_zero is not supported: absence from the frequency "
                "reference must not be recoded as AF=0. Change the action for "
                f"{STATUS_SITE_ABSENT!r} instead."
            )
        missing = [status for status in ALL_STATUSES if status not in self.actions]
        if missing:
            raise PolicyError(f"missingness policy has no action for statuses: {missing}")
        bad = {s: a for s, a in self.actions.items() if a not in ACTIONS}
        if bad:
            raise PolicyError(f"unknown missingness actions: {bad}")

    @classmethod
    def from_config(
        cls, poc_config: Mapping[str, Any], block_name: str = "missingness"
    ) -> "MissingnessPolicy":
        """Build a policy from one ``frequency.<block_name>`` block.

        ``missingness`` is the primary policy. Other blocks (currently
        ``missingness_sensitivity``) are alternative policies run alongside it;
        selecting one never changes the primary.
        """
        frequency = poc_config["frequency"]
        try:
            block = frequency[block_name]
        except KeyError as exc:
            raise PolicyError(f"no frequency.{block_name} block in the configuration") from exc
        default = block.get("default_action", ACTION_RETAIN)
        actions = {
            status: str(spec.get("action", default))
            for status, spec in (block.get("statuses") or {}).items()
        }
        return cls(
            actions=actions,
            use_filtered_records=bool(frequency.get("use_filtered_records", False)),
            treat_absent_as_af_zero=bool(block.get("treat_absent_as_af_zero", False)),
            policy_id=str(block.get("policy_id", block_name)),
            role=str(block.get("role", "primary")),
        )

    @classmethod
    def all_from_config(
        cls, poc_config: Mapping[str, Any]
    ) -> list["MissingnessPolicy"]:
        """Every policy Layer 1 runs, primary first.

        The primary policy is whichever entry declares ``role: primary``; the
        order is asserted rather than assumed so a configuration edit cannot
        quietly promote a sensitivity analysis to the headline result.
        """
        declared = poc_config["frequency"].get("policies")
        if not declared:
            return [cls.from_config(poc_config)]
        policies = [cls.from_config(poc_config, entry["block"]) for entry in declared]
        primary = [p for p in policies if p.role == "primary"]
        if len(primary) != 1:
            raise PolicyError(
                f"exactly one policy must have role 'primary', found {len(primary)}"
            )
        if policies[0].role != "primary":
            raise PolicyError("the primary policy must be listed first in frequency.policies")
        for entry, policy in zip(declared, policies):
            if entry.get("id") and entry["id"] != policy.policy_id:
                raise PolicyError(
                    f"frequency.policies declares id {entry['id']!r} but block "
                    f"{entry['block']!r} has policy_id {policy.policy_id!r}"
                )
        return policies

    def action_for(self, status: str) -> str:
        return self.actions[status]


@dataclass(frozen=True)
class FrequencyAnnotation:
    """The frequency evidence retrieved for one normalized variant key.

    ``matched`` is False when the frequency reference has no record for the key.
    ``group_af``/``group_an`` hold only the groups the reference reported; a
    group absent from the mapping and a group mapped to ``None`` are both
    treated as "not reported".

    ``group_ac`` is additive and defaults to empty. No frequency rule reads it —
    ``group_max_af`` compares frequencies, and ``classify`` uses the global count only —
    so every existing decision is unchanged whether it is populated or not. It exists
    because a group's allele count cannot be recovered from ``group_af x group_an``: gnomAD
    publishes AF to about six significant figures, so the product is off by one at large
    counts, and the reference-perturbation axis subtracts those counts exactly.
    """

    matched: bool
    filter_pass: bool | None = None
    global_af: float | None = None
    global_ac: int | None = None
    global_an: int | None = None
    group_af: Mapping[str, float | None] = field(default_factory=dict)
    group_an: Mapping[str, int | None] = field(default_factory=dict)
    group_ac: Mapping[str, int | None] = field(default_factory=dict)

    @classmethod
    def absent(cls) -> "FrequencyAnnotation":
        return cls(matched=False)


@dataclass(frozen=True)
class GroupMaxResult:
    af: float | None
    group: str | None
    n_groups_observed: int
    n_groups_considered: int


@dataclass(frozen=True)
class FrequencyEvaluation:
    """Outcome of applying one filtering configuration to one variant."""

    statistic: str
    threshold: float
    af: float | None
    status: str
    action: str
    is_candidate: bool
    group_max_group: str | None = None
    n_groups_observed: int = 0


def augmented_group_max_policy(policy: GroupMaxPolicy, group: str) -> GroupMaxPolicy:
    """The configured group-max policy, widened to also read ``group``.

    This exists for one situation only: a group the configured rule deliberately EXCLUDES,
    whose contribution the experiment wants to measure. gnomAD's grpmax definition omits the
    bottlenecked Finnish and Ashkenazi Jewish groups and the unassigned "Remaining" group, and
    ``configs/poc.yaml`` follows that. Varying such a group's component under the ordinary rule
    measures nothing at all, because the rule never reads it -- the curve would be flat and the
    flatness would look like a finding.

    So the augmentation is explicit and local. The returned policy is a NEW object; the
    configured six-group rule is not mutated, not reordered and not reinterpreted, and every
    other condition keeps reading it unchanged. The group is appended last, so the comparison is
    exactly "the six-group maximum" against "the maximum of those six plus this one".

    Refuses when the group is already included: that would mean the caller believes it is
    augmenting when it is not, and the resulting curve would be the ordinary downsampled-group
    curve under an augmentation label.
    """
    if group in policy.included_groups:
        raise PolicyError(
            f"{group!r} is already in included_groups, so there is nothing to augment. Use the "
            "ordinary downsampled-group condition; labelling it an augmentation would misstate "
            "what was compared.")
    return GroupMaxPolicy(
        included_groups=tuple(policy.included_groups) + (group,),
        # The group stops being excluded for this condition only, and the record says so.
        excluded_groups=tuple(g for g in policy.excluded_groups if g != group),
        require_positive_an=policy.require_positive_an,
        min_group_an=policy.min_group_an,
    )


def group_max_af(
    annotation: FrequencyAnnotation, policy: GroupMaxPolicy
) -> GroupMaxResult:
    """Maximum allele frequency across the approved genetic-ancestry groups.

    A group is *observed* only when it reports a numeric AF and, if
    ``require_positive_an`` is set, an allele number above zero (and above
    ``min_group_an`` when configured). Unobserved groups are skipped, never
    counted as zero.
    """
    best_af: float | None = None
    best_group: str | None = None
    observed = 0
    for group in policy.included_groups:
        af = annotation.group_af.get(group)
        if af is None:
            continue
        an = annotation.group_an.get(group)
        if policy.require_positive_an and not (an is not None and an > 0):
            continue
        if policy.min_group_an is not None and (an is None or an < policy.min_group_an):
            continue
        observed += 1
        if best_af is None or af > best_af:
            best_af, best_group = float(af), group
    return GroupMaxResult(
        af=best_af,
        group=best_group,
        n_groups_observed=observed,
        n_groups_considered=len(policy.included_groups),
    )


def classify(
    annotation: FrequencyAnnotation,
    statistic: str,
    group_policy: GroupMaxPolicy,
    missingness: MissingnessPolicy,
) -> tuple[str, float | None, GroupMaxResult | None]:
    """Assign the missing-frequency status and the frequency to be compared."""
    if statistic not in STATISTICS:
        raise ValueError(f"Unknown frequency statistic: {statistic!r}")

    if not annotation.matched:
        return STATUS_SITE_ABSENT, None, None

    if annotation.filter_pass is False and not missingness.use_filtered_records:
        return STATUS_PRESENT_FILTERED, None, None

    if annotation.global_ac == 0:
        # A record exists but carries no called alternate allele. This is
        # evidence of absence, so 0.0 is the correct frequency to compare.
        return STATUS_PRESENT_AC_ZERO, 0.0, None

    if statistic == STATISTIC_GLOBAL_AF:
        if annotation.global_af is None:
            return STATUS_MISSING_GLOBAL_AF, None, None
        return STATUS_PRESENT, float(annotation.global_af), None

    result = group_max_af(annotation, group_policy)
    if result.n_groups_observed == 0:
        return STATUS_NO_GROUP_AF, None, result
    if result.n_groups_observed < result.n_groups_considered:
        return STATUS_PARTIAL_GROUP_AF, result.af, result
    return STATUS_PRESENT, result.af, result


def evaluate(
    annotation: FrequencyAnnotation,
    statistic: str,
    threshold: float,
    group_policy: GroupMaxPolicy,
    missingness: MissingnessPolicy,
) -> FrequencyEvaluation:
    """Decide whether one variant survives one frequency configuration.

    ``is_candidate`` is the Layer-1 outcome: the variant contributes to the
    candidate burden of the background carrying it. Variants whose status has
    action ``retain_as_candidate`` survive without a frequency comparison,
    which is the conservative choice for a rare-disease filter, and their status
    is returned so that the burden can be decomposed by status.
    """
    status, af, group_result = classify(annotation, statistic, group_policy, missingness)
    action = missingness.action_for(status)

    if action == ACTION_EVALUATE:
        if af is None:
            raise PolicyError(
                f"status {status!r} has action 'evaluate' but no frequency was resolved"
            )
        is_candidate = af < threshold
    elif action == ACTION_RETAIN:
        is_candidate = True
    else:
        is_candidate = False

    return FrequencyEvaluation(
        statistic=statistic,
        threshold=float(threshold),
        af=af,
        status=status,
        action=action,
        is_candidate=is_candidate,
        group_max_group=group_result.group if group_result else None,
        n_groups_observed=group_result.n_groups_observed if group_result else 0,
    )
