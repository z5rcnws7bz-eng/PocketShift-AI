"""Create and verify a frozen structural holdout without outcome data."""
from collections import Counter, defaultdict
from itertools import combinations


def pair_key(a, b):
    return tuple(sorted((a, b)))


def eligible_chains(domains, minimum_coverage):
    return {
        key for key, row in domains.items()
        if row["observed_residues"] > 0 and row["superfamilies"]
        and 100 * row["classified_observed_residues"] >= minimum_coverage * row["observed_residues"]
    }


def stricter_cohort(cohort, domains, pair_scores, rules):
    rows = {row["key"]: row for row in cohort}
    if len(rows) != len(cohort) or set(rows) != set(domains):
        raise ValueError("CATH records must cover the original cohort exactly")
    eligible = eligible_chains(domains, rules["minimum_cath_coverage_percent"])
    if set(pair_scores) != set(combinations(sorted(eligible), 2)):
        raise ValueError("Structural alignments must cover all unordered eligible pairs exactly")
    parent = {key: key for key in eligible}

    def find(key):
        while parent[key] != key:
            parent[key] = parent[parent[key]]
            key = parent[key]
        return key

    def link(a, b):
        first, second = sorted((find(a), find(b)))
        parent[second] = first

    keys = {}
    for chain in sorted(eligible):
        ancestry = [("sequence", rows[chain]["family"])]
        ancestry.extend(("cath", domain) for domain in domains[chain]["superfamilies"])
        for identity in ancestry:
            link(chain, keys.setdefault(identity, chain))
    structural_edges = [
        pair for pair, score in pair_scores.items()
        if min(score) >= rules["minimum_bidirectional_tm_score"]
    ]
    for a, b in structural_edges:
        link(a, b)

    components = {key: find(key) for key in sorted(eligible)}
    owner = {}
    for split in rules["priority"]:
        for chain, family in components.items():
            if rows[chain]["split"] == split:
                owner.setdefault(family, split)
    selected = []
    attrition = defaultdict(Counter)
    membership = []
    for chain, row in sorted(rows.items()):
        family = components.get(chain)
        split = row["split"]
        if not family:
            disposition = "cath_coverage_below_threshold"
        elif split != owner[family]:
            disposition = f"component_reserved_for_{owner[family]}"
        else:
            disposition = "retained"
            selected.append({**row, "sequence_family": row["family"], "family": family})
        attrition[split][disposition] += 1
        membership.append({"key": chain, "source_split": split, "component": family,
                           "disposition": disposition})
    retained = {row["key"]: row for row in selected}
    retained_components = defaultdict(set)
    cross_partition = Counter()
    for (a, b), score in pair_scores.items():
        if a not in retained or b not in retained or retained[a]["split"] == retained[b]["split"]:
            continue
        cross_partition["pairs_checked"] += 1
        cross_partition["shared_sequence"] += rows[a]["family"] == rows[b]["family"]
        cross_partition["shared_cath"] += bool(domains[a]["superfamilies"].keys() & domains[b]["superfamilies"].keys())
        cross_partition["high_tm"] += min(score) >= rules["minimum_bidirectional_tm_score"]
    for row in selected:
        retained_components[row["split"]].add(row["family"])
    if set(retained_components) != set(rules["priority"]):
        raise ValueError("A specified partition is empty after structural pruning")
    if any(cross_partition[key] for key in ("shared_sequence", "shared_cath", "high_tm")):
        raise ValueError("A structural or sequence family crosses the retained partitions")
    return selected, membership, {
        "eligible_chains": len(eligible),
        "eligible_pairs": len(pair_scores),
        "high_similarity_pairs": len(structural_edges),
        "original_chains": dict(Counter(row["split"] for row in cohort)),
        "retained_chains": dict(Counter(row["split"] for row in selected)),
        "retained_components": {split: len(families) for split, families in retained_components.items()},
        "attrition": {split: dict(counts) for split, counts in attrition.items()},
        "eligible_components": len(set(components.values())),
        "cross_partition_checks": dict(cross_partition),
    }
