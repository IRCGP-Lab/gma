"""gma_rdb tables used by the judgement (read from the verified bundle folder)."""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..errors import ResourceError

MODES = ("whov3", "whov3_tbp_lit")


def read_tsv(path: Path) -> list[dict[str, str]]:
    try:
        with path.open(encoding="utf-8", newline="") as h:
            return list(csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE))
    except OSError as exc:
        raise ResourceError(f"cannot read {path}: {exc}") from exc


@dataclass
class Rdb:
    """Tables of one gma_rdb bundle. params: interpretation parameters (resolved values,
    keys without the 'interpretation.' prefix)."""

    root: Path
    params: dict[str, Any]
    catalogue: list[dict[str, str]] = field(default_factory=list)
    by_key: dict = field(default_factory=lambda: defaultdict(list))
    by_aa: dict = field(default_factory=lambda: defaultdict(list))
    by_name: dict = field(default_factory=lambda: defaultdict(list))
    tier: dict = field(default_factory=dict)
    drugs: list[dict[str, str]] = field(default_factory=list)
    seqless: list[dict[str, str]] = field(default_factory=list)
    exclusions: dict = field(default_factory=dict)
    lof: dict = field(default_factory=dict)
    lof_effects: set = field(default_factory=set)
    rrdr: dict = field(default_factory=dict)
    noisy: set = field(default_factory=set)
    ahpc: dict = field(default_factory=dict)
    epistasis: list[dict[str, str]] = field(default_factory=list)
    species: list[dict[str, str]] = field(default_factory=list)
    additive: list[dict[str, str]] = field(default_factory=list)
    level_rules: list[dict[str, str]] = field(default_factory=list)
    large_deletion: list[dict[str, str]] = field(default_factory=list)
    lmp_key: dict = field(default_factory=dict)
    lmp_aa: dict = field(default_factory=dict)

    @classmethod
    def load(cls, root: Path, params: dict[str, Any]) -> Rdb:
        r = cls(root=Path(root), params=dict(params))
        r.catalogue = read_tsv(r.root / "catalogue.tsv")
        for row in r.catalogue:
            if row["pos"]:
                r.by_key[(int(row["pos"]), row["ref"], row["alt"])].append(row)
            if row["aa_key"]:
                r.by_aa[row["aa_key"]].append(row)
            r.by_name[row["variant"]].append(row)
            if row["source"] == "WHO_v3" and row["tier"]:
                r.tier.setdefault((row["gene"], row["drug"]), row["tier"])
        r.drugs = sorted(read_tsv(r.root / "drugs.tsv"), key=lambda d: int(d["order"]))
        r.seqless = read_tsv(r.root / "match/seqless_deletions.tsv")
        r.exclusions = {(int(e["pos"]), e["ref"], e["alt"]): e
                        for e in read_tsv(r.root / "match/exclusions.tsv")}
        for row in read_tsv(r.root / "rules/lof_rules.tsv"):
            for d in row["drugs"].split(","):
                r.lof[(row["gene"], d)] = row
            r.lof_effects |= {x.strip() for x in row["lof_effects"].split(",")}
        r.rrdr = read_tsv(r.root / "rules/rrdr.tsv")[0]
        r.noisy = {int(x["pos"]) for x in read_tsv(r.root / "rules/noisy_positions.tsv")}
        r.ahpc = read_tsv(r.root / "rules/ahpc_rule.tsv")[0]
        r.epistasis = read_tsv(r.root / "rules/epistasis_pairs.tsv")
        r.species = read_tsv(r.root / "rules/species_rules.tsv")
        r.additive = read_tsv(r.root / "rules/additive_rules.tsv")
        r.level_rules = read_tsv(r.root / "rules/resistance_level_rules.tsv")
        r.large_deletion = read_tsv(r.root / "rules/large_deletion_genes.tsv")
        for row in read_tsv(r.root / "match/lineage_marker_positions.tsv"):
            flag = f"{row['marker_type'].split(' (')[0]} ({row['label']})"
            if row["pos"] and row["alt"]:
                r.lmp_key[(int(row["pos"]), row["ref"], row["alt"])] = flag
            if row["aa_key"]:
                r.lmp_aa[row["aa_key"]] = flag
        return r

    # ------------------------------------------------------------------ parameters
    def p(self, name: str) -> Any:
        try:
            return self.params[name]
        except KeyError as exc:
            raise ResourceError(f"interpretation parameter {name} missing") from exc

    def f(self, name: str) -> float:
        return float(self.p(name))

    # ------------------------------------------------------------------ drugs
    def base_drugs(self) -> list[str]:
        return [d["code"] for d in self.drugs if not d["inherit_from"]]

    def drug_codes(self) -> list[str]:
        return [d["code"] for d in self.drugs]

    def children(self, drug: str) -> list[str]:
        return [d["code"] for d in self.drugs if d["inherit_from"] == drug]

    def parent(self, drug: str) -> str:
        return next((d["inherit_from"] for d in self.drugs if d["code"] == drug), "") or drug

    def drug_in_mode(self, drug: str, mode: str) -> bool:
        row = next(d for d in self.drugs if d["code"] == drug)
        return mode in row["modes"].split(";")

    # ------------------------------------------------------------------ resistance level
    def gene_level(self, drug: str, gene: str) -> str:
        """Gene-level resistance level of rules/resistance_level_rules.tsv (INH katG/inhA)."""
        for row in self.level_rules:
            drugs = [x.strip() for x in row["drug"].split(",")]
            genes = [x.strip() for x in row["gene"].split(",")]
            if drug in drugs and gene in genes and row["scope"].startswith("all"):
                return row["level"]
        return ""
