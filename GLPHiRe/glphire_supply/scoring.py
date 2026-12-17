"""Receptor-wise prefiltering and ranking for one completed iteration."""

from fractions import Fraction

import pandas as pd

RECEPTORS = ("GLP1R_7VBH", "GCGR_7V35", "GIPR_7FIN")


def reference_limits(references):
    """Return (least favorable raw score, divisor) for each receptor."""
    limits = {}
    for receptor in RECEPTORS:
        # Table S1 has blanks outside the assigned receptor profile.
        values = [Fraction(str(x)) for x in references[receptor].dropna()]
        if not values or max(values) >= 0:
            raise ValueError(f"{receptor} requires finite, negative seed scores")
        limits[receptor] = (max(values), abs(min(values)))
    return limits


def rank_candidates(raw, references, threshold):
    """Rank prefiltered candidates. Apply the cutoff before any display rounding.

    Input scores come from decimal text. Use exact ratios for comparisons,
    including equality at the composite threshold. Keep raw scores separately.
    """
    limits = reference_limits(references)
    cutoff = Fraction(str(threshold))
    if raw["ID"].isna().any() or not raw["ID"].is_unique or raw["peptides"].isna().any():
        raise ValueError("A sequence and a unique ID are required for every candidate")
    ranked = []
    for record in raw.to_dict("records"):
        scores = {r: Fraction(str(record[r])) for r in RECEPTORS}
        # Reject positive scores here, before taking absolute values.
        if any(scores[r] > limits[r][0] for r in RECEPTORS):
            continue
        ratios = {r: abs(scores[r]) / limits[r][1] for r in RECEPTORS}
        mean = sum(ratios.values()) / len(RECEPTORS)
        row = {"ID": record["ID"], "peptides": record["peptides"],
               **{r: float(ratios[r]) for r in RECEPTORS},
               "average_score": float(mean), "eligible": mean >= cutoff}
        ranked.append((mean, row))

    # Ties retain input order. The first eligible entry is the only feedback.
    ranked.sort(key=lambda item: item[0], reverse=True)
    columns = ["ID", "peptides", *RECEPTORS, "average_score", "eligible"]
    return pd.DataFrame([row for _, row in ranked], columns=columns)


def feedback_sequence(ranked):
    eligible = ranked.loc[ranked["eligible"].eq(True)]
    return None if eligible.empty else eligible.iloc[0]["peptides"]
