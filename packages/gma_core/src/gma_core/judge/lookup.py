"""Catalogue matching of one variant record (DECISIONS §75; port of the GMA database build
v2db/build/lookup.py RDBLookup.record_rows, with the release tables of the pinned bundle).

Per selected annotation entry (WHO gene region) and drug of drugs.tsv (derived drugs copy
their parent's row), the first step with a WHO v3 row of the drug decides (v2.1 L16, PI 11-29: the
amino-acid steps come before the overlap with a sequence-less deletion, so an exact WHO name wins over
a deletion that only covers the same stretch):
  1. Nucleotide          exact left-normalised POS/REF/ALT of a WHO v3 row of the gene
  2. Amino acid          aa key <locus_tag>:<codon(s)>:<ref>><alt> of the selected effect
                         (gene body; missense, stop_gained, in-frame indels, start_lost,
                         stop_lost)
  3. Amino acid (equivalent)  v2.1 L15: an in-frame deletion, duplication, insertion or delins that
                         gives the same protein as an amino-acid-only WHO v3 row of the gene
                         (AaEquivalence: both written as one change of the reference protein, shifted
                         to the C-terminal end inside a repeat, HGVS 3' rule; 'dup' = insertion of the
                         duplicated residues)
  4. Nucleotide (overlap) sequence-less WHO deletion of the gene, reciprocal overlap >=
                         seqless_deletion_min_reciprocal_overlap
  5. Rule                LoF (rules/lof_rules.tsv), RRDR (rules/rrdr.tsv), silent
                         (rules/silent_rule.tsv); otherwise unlisted Group 3 (inside the WHO
                         gene regions of a gene with a WHO tier for the drug)
  v2.0 order: 1, 4, 2, 5 (no step 3). Step 3 needs the reference (Judge with a genome).
  TB-Profiler rows (same key, aa key or codon-level missense) give R only in whov3_tbp_lit
  for a WHO Group 3 / unlisted result (WHO v3 > TB-Profiler); in whov3 they are reference
  only. Records of match/exclusions.tsv are not interpreted.
The VAF-dependent parts (U, heteroresistance, reporting threshold) are applied by calls.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from ..variants.annotate import AA1, CODON_AA1, Selected, affected_interval, fix_protein_name
from ..variants.genes import GeneModels
from ..variants.reference import revcomp
from .rdb import Rdb

AA_EFFECTS = {"missense_variant", "stop_gained", "inframe_deletion", "inframe_insertion", "stop_lost",
              "start_lost"}
_INFRAME = re.compile(r"^(?P<r1>[A-Z][a-z]{2})(?P<n1>\d+)(?:_(?P<r2>[A-Z][a-z]{2})(?P<n2>\d+))?"
                      r"(?P<kind>delins|del|dup|ins)(?P<res>(?:[A-Z][a-z]{2})*)$")


def protein_of(gene, genome) -> str:
    """Reference protein (one-letter codes; first residue M as WHO Annex A)."""
    seq = genome.fetch(gene.left, gene.right).upper()
    if gene.strand == "-":
        seq = revcomp(seq)
    aa = [CODON_AA1.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3)]
    if aa:
        aa[0] = "M"
    return "".join(aa)


def _one_letter(res: str) -> str | None:
    out = []
    for i in range(0, len(res), 3):
        a = AA1.get(res[i:i + 3])
        if a is None or a == "*":
            return None
        out.append(a)
    return "".join(out)


def inframe_change(hgvs_p: str, prot: str) -> tuple[int, int, str] | None:
    """(start, deleted residues, inserted residues) of an in-frame deletion, duplication, insertion or
    delins written in HGVS p. (three-letter codes), in canonical form: common residues trimmed, a pure
    insertion or deletion shifted to the C-terminal end inside a repeat (HGVS 3' rule); start is the
    0-based index of the first changed residue (of the residue after an insertion). None when the text is
    no such change or its residues do not match the reference protein."""
    body = fix_protein_name(hgvs_p)[2:] if hgvs_p.startswith("p.") else ""
    m = _INFRAME.match(body)
    if not m:
        return None
    n1 = int(m["n1"])
    n2 = int(m["n2"]) if m["n2"] else n1
    if not (1 <= n1 <= n2 <= len(prot)) or prot[n1 - 1] != AA1.get(m["r1"]) or \
            (m["r2"] and prot[n2 - 1] != AA1.get(m["r2"])):
        return None
    res = _one_letter(m["res"])
    if res is None:
        return None
    kind = m["kind"]
    if kind == "del" and not res:
        start, dl, ins = n1 - 1, n2 - n1 + 1, ""
    elif kind == "dup" and not res:
        start, dl, ins = n2, 0, prot[n1 - 1:n2]
    elif kind == "ins" and res and m["n2"] and n2 == n1 + 1:
        start, dl, ins = n1, 0, res
    elif kind == "delins" and res:
        start, dl, ins = n1 - 1, n2 - n1 + 1, res
    else:
        return None
    dele = prot[start:start + dl]
    while dele and ins and dele[0] == ins[0]:
        dele, ins, start = dele[1:], ins[1:], start + 1
    while dele and ins and dele[-1] == ins[-1]:
        dele, ins = dele[:-1], ins[:-1]
    dl = len(dele)
    if dl == 0 and not ins:
        return None
    if dl == 0:
        while start < len(prot) and prot[start] == ins[0]:
            ins, start = ins[1:] + prot[start], start + 1
    elif not ins:
        while start + dl < len(prot) and prot[start] == prot[start + dl]:
            start += 1
    return start, dl, ins


class AaEquivalence:
    """Amino-acid-only WHO v3 rows of in-frame changes by their canonical change (lookup step 3, L15)."""

    def __init__(self, rdb: Rdb, genome):
        self.genes = GeneModels(rdb.root / "regions/gene_regions.tsv")
        self.genome = genome
        self._prot: dict[str, str] = {}
        self.index: dict[tuple, list[dict]] = {}
        for row in rdb.catalogue:
            if row["source"] != "WHO_v3" or row["pos"] or not row["aa_key"] or "_p." not in row["variant"]:
                continue
            c = self.canonical(row["locus_tag"], "p." + row["variant"].split("_p.", 1)[1])
            if c is not None:
                self.index.setdefault(c, []).append(row)

    def protein(self, locus_tag: str) -> str | None:
        if locus_tag not in self._prot:
            g = self.genes.by_lt.get(locus_tag)
            self._prot[locus_tag] = "" if g is None or g.is_rna else protein_of(g, self.genome)
        return self._prot[locus_tag] or None

    def canonical(self, locus_tag: str, hgvs_p: str) -> tuple | None:
        prot = self.protein(locus_tag)
        c = inframe_change(hgvs_p, prot) if prot else None
        return None if c is None else (locus_tag, *c)

    def rows(self, s: Selected) -> list[dict]:
        if s.who_region != "body" or s.effect not in AA_EFFECTS or not s.hgvs_p:
            return []
        c = self.canonical(s.locus_tag, s.hgvs_p)
        return self.index.get(c, []) if c else []


_EQUIV: dict[tuple[str, str], AaEquivalence] = {}


def equivalence(rdb: Rdb, genome) -> AaEquivalence:
    key = (str(rdb.root), str(genome.path))
    if key not in _EQUIV:
        _EQUIV[key] = AaEquivalence(rdb, genome)
    return _EQUIV[key]
SEL_COLUMNS = ("gene", "locus_tag", "who_region", "effect", "hgvs_c", "hgvs_p", "name", "is_lof",
               "is_silent", "lof_excluded")
_AA3 = r"[A-Z][a-z]{2}"


@dataclass
class Record:
    """One row of <s>.variants_annotated.tsv."""

    pos: int
    ref: str
    alt: str
    kind: str
    components: list[str]
    depth: int
    ad_ref: int
    ad_alt: int
    adf_alt: int
    adr_alt: int
    vaf: float
    alt_fragments: int
    mnv: str
    note: str
    selected: list[Selected]
    other_names: list[str]
    csq_check: str
    row: dict[str, str] = field(default_factory=dict)
    group: str = "-"          # codon group of a haplotype record (§84(draft))
    window: str = "-"         # evidence-criteria window '<start>:<ref_w>><alt_w>'
    call_vaf: float | None = None  # VAF used for the call (sum over haplotypes, §84(draft))
    extra_notes: list[str] = field(default_factory=list)  # e.g. Amp primer overlap (§84(draft))
    exclusion: str = ""       # v2.2 registration 3.5: not used for the call (the note says why)

    @property
    def vaf_for_call(self) -> float:
        return self.vaf if self.call_vaf is None else self.call_vaf

    @property
    def key(self) -> str:
        return f"{self.pos}:{self.ref}:{self.alt}"

    @classmethod
    def from_row(cls, r: dict[str, str]) -> Record:
        cols = {c: (r[c].split("|") if r[c] != "-" else []) for c in SEL_COLUMNS}
        n = len(cols["gene"])
        sel = []
        for i in range(n):
            v = {c: (cols[c][i] if i < len(cols[c]) else "") for c in SEL_COLUMNS}
            sel.append(Selected(gene=v["gene"], locus_tag=v["locus_tag"], who_region=v["who_region"],
                                effect_raw=v["effect"], effect=v["effect"], hgvs_c=v["hgvs_c"],
                                hgvs_p=v["hgvs_p"], name=v["name"], is_silent=v["is_silent"] == "True",
                                is_lof=v["is_lof"] == "True", lof_excluded=v["lof_excluded"]))
        return cls(pos=int(r["pos"]), ref=r["ref"], alt=r["alt"], kind=r["kind"],
                   components=r["components"].split(";"), depth=int(r["depth"]),
                   ad_ref=int(r["ad_ref"]), ad_alt=int(r["ad_alt"]), adf_alt=int(r["adf_alt"]),
                   adr_alt=int(r["adr_alt"]), vaf=float(r["allele_vaf"]),
                   alt_fragments=int(r["alt_fragments"]), mnv=r["mnv"], note=r.get("note", "-"),
                   selected=sel, other_names=[x for x in r["other_names"].split(";") if x and x != "-"],
                   csq_check=r["csq_check"], row=dict(r), group=r.get("codon_group", "-"),
                   window=r.get("window", "-"))


@dataclass
class Hit:
    """One (record, selected entry, drug) result of the catalogue and rule lookup."""

    record: Record
    sel: Selected | None
    drug: str
    gene: str
    name: str
    entry_ids: list[str]
    source: str
    overlap_level: str
    grade: str
    tier: str
    call: str               # R / U / S / '' (no call) before VAF rules; N/A for PAS in whov3
    rule: str
    resistance_level: str
    evidence: str
    flags: list[str]
    notes: list[str]
    other_names: list[str]
    inherited_from: str = ""


def aa_key(locus_tag: str, hgvs_p: str) -> str:
    """aa key of a selected entry (port of v2db/vcf/hgvs2vcf.aa_key, keys only)."""
    if not hgvs_p:
        return ""
    body = fix_protein_name(hgvs_p)[2:]
    if body == "0?":
        return f"{locus_tag}:p.0?"
    m = re.match(rf"^(?P<r1>{_AA3})(?P<n1>\d+)(?:_(?P<r2>{_AA3})(?P<n2>\d+))?(?P<rest>.*)$", body)
    if not m:
        m2 = re.match(rf"^(?P<refs>(?:{_AA3}){{2,}})(?P<n1>\d+)\*$", body)
        if m2:
            refs, n1 = m2.group("refs"), int(m2.group("n1"))
            k = len(refs) // 3
            return f"{locus_tag}:{n1}-{n1 + k - 1}:{refs}>*"
        return ""
    r1, n1, r2, n2, rest = m.group("r1"), int(m.group("n1")), m.group("r2"), m.group("n2"), m.group("rest")
    n2 = int(n2) if n2 else n1
    ref = r1 if not r2 else f"{r1}_{r2}"
    if rest == "?":
        alt = "?"
    elif rest == "*":
        alt = "*"
    elif re.match(rf"^(Ter|\*)?{_AA3}ext\*\?$|^ext\*\?$|^{_AA3}ext\*\d+$", rest):
        alt = rest
    elif rest in ("del", "dup"):
        alt = rest
    elif rest.startswith("delins"):
        alt = rest[6:]
    elif rest.startswith("ins"):
        alt = rest[3:]
    elif re.fullmatch(_AA3, rest) or rest == "fs" or re.match(rf"^{_AA3}fs", rest):
        alt = rest
    else:
        return ""
    span = f"{n1}" if n1 == n2 else f"{n1}-{n2}"
    return f"{locus_tag}:{span}:{ref}>{alt}"


def default_call(grade: str, tier: str) -> str:
    if grade in ("1", "2"):
        return "R"
    if grade == "3":
        return "U" if tier == "1" else ""
    return "S" if grade in ("4", "5") else ""


def seqless_match(rdb: Rdb, pos: int, ref: str, alt: str, locus_tag: str) -> list[dict]:
    if not (len(ref) > len(alt) and ref.startswith(alt)):
        return []
    a, b = pos + len(alt), pos + len(ref) - 1
    n = b - a + 1
    hits = []
    for w in rdb.seqless:
        if w["locus_tag"] != locus_tag:
            continue
        s, e = int(w["start"]), int(w["end"])
        ov = min(b, e) - max(a, s) + 1
        if ov <= 0:
            continue
        frac = min(ov / n, ov / (e - s + 1))
        if frac >= rdb.f("seqless_deletion_min_reciprocal_overlap"):
            hits.append((-frac, w["who_name"], w))
    return [h[2] for h in sorted(hits, key=lambda h: (h[0], h[1]))]


def rrdr_hit(rdb: Rdb, s: Selected, pos: int, ref: str, alt: str) -> bool:
    if s.gene != rdb.rrdr["gene"] or s.who_region != "body" or s.is_silent:
        return False
    a, b = affected_interval(pos, ref, alt)
    return int(rdb.rrdr["genomic_start"]) <= b and a <= int(rdb.rrdr["genomic_end"])


def mode_level_default(rdb: Rdb, drug: str, gene: str, call: str) -> str:
    return rdb.gene_level(drug, gene) if call == "R" else ""


def lookup(rdb: Rdb, rec: Record, mode: str, equiv: AaEquivalence | None = None
           ) -> tuple[list[Hit], dict | None]:
    """Hits of one record; second value: the exclusion row when the record is excluded. equiv: step 3
    (None: no protein-level equivalence)."""
    pos, ref, alt = rec.pos, rec.ref, rec.alt
    excl = rdb.exclusions.get((pos, ref, alt))
    if excl is not None:
        return [], excl
    a, b = affected_interval(pos, ref, alt)
    noisy = any(a <= p <= b for p in rdb.noisy)
    out: list[Hit] = []
    for s in rec.selected:
        ak = aa_key(s.locus_tag, s.hgvs_p) if (s.who_region == "body" and s.effect in AA_EFFECTS) else ""
        codon_any = f"{s.locus_tag}:{ak.split(':')[1]}:any>missense" \
            if (s.effect == "missense_variant" and ak) else ""
        seq_hits = seqless_match(rdb, pos, ref, alt, s.locus_tag)
        equiv_rows = equiv.rows(s) if equiv is not None else []
        for d in rdb.base_drugs():
            tier = rdb.tier.get((s.gene, d), "")
            who, basis, grade, rule = [], "", "", ""
            cands = [r for r in rdb.by_key.get((pos, ref, alt), []) if r["source"] == "WHO_v3"
                     and r["drug"] == d and r["gene"] == s.gene]
            if cands:
                who, basis = cands, "Nucleotide"
            if not who and ak:
                c = [r for r in rdb.by_aa.get(ak, []) if r["source"] == "WHO_v3" and r["drug"] == d]
                if c:
                    who, basis = c, "Amino acid"
            if not who and equiv_rows:
                c = [r for r in equiv_rows if r["drug"] == d]
                if c:
                    who, basis = c, "Amino acid (equivalent)"
            if not who:
                for w in seq_hits:
                    c = [r for r in rdb.by_name.get(w["who_name"], []) if r["drug"] == d]
                    if c:
                        who, basis = c, "Nucleotide (overlap)"
                        break
            if who:
                grade = who[0]["grade"]
                tier = who[0]["tier"] or tier
                rule = "WHO list"
            elif (tier or (s.gene, d) in rdb.lof) and s.who_region in ("body", "upstream"):
                if s.is_lof and (s.gene, d) in rdb.lof:
                    grade, basis = rdb.lof[(s.gene, d)]["assigned_grade"], "Rule"
                    rule = f"LoF rule ({s.gene})"
                elif d in rdb.rrdr["drugs"].split(",") and rrdr_hit(rdb, s, pos, ref, alt):
                    grade, basis, rule = rdb.rrdr["assigned_grade"], "Rule", "RRDR rule"
                elif s.is_silent:
                    grade, basis, rule = "4", "Rule", "silent rule"
                else:
                    grade, basis, rule = "3", "", "unlisted (Group 3)"
            tbp = [r for r in rdb.by_key.get((pos, ref, alt), []) + rdb.by_aa.get(ak, []) +
                   rdb.by_aa.get(codon_any, []) if r["source"] == "TB-Profiler" and r["drug"] == d]
            tbp = list({r["entry_id"]: r for r in tbp}.values())
            if not grade and not tbp:
                continue
            call = default_call(grade, tier) if grade else ""
            evidence = "WHO v3" if grade else ""
            flags: list[str] = []
            notes: list[str] = []
            for r in who:
                flags += [f for f in r["flags"].split("; ") if f and f not in flags]
            lvl = who[0]["resistance_level"] if who else mode_level_default(rdb, d, s.gene, call)
            if tbp:
                if mode == "whov3":
                    notes.append("Reference only (not used in WHO v3 mode)")
                elif grade in ("1", "2"):
                    notes.append("TB-Profiler R (WHO v3 decides)")
                elif grade in ("4", "5"):
                    if "Conflict: TB-Profiler R" not in flags:
                        flags.append("Conflict: TB-Profiler R")
                else:
                    call, evidence, rule = "R", "TB-Profiler", "TB-Profiler literature"
                    lvl = tbp[0]["resistance_level"] or rdb.gene_level(d, s.gene)
            if not rdb.drug_in_mode(d, mode):
                call, evidence = "N/A", ""
            if noisy and "Noisy position" not in flags:
                flags.append("Noisy position")
            lm = rdb.lmp_key.get((pos, ref, alt)) or rdb.lmp_aa.get(ak)
            if lm and not any(f.startswith(("Lineage marker", "Sub-clade marker")) for f in flags):
                flags.append(lm)
            others: list[str] = []
            for r in who + tbp:
                others += [o for o in r["other_names"].split("; ") if o and o not in others]
            others += [o for o in rec.other_names if o not in others]
            hit = Hit(record=rec, sel=s, drug=d, gene=s.gene, name=s.name,
                      entry_ids=[r["entry_id"] for r in who + tbp],
                      source="+".join(sorted({r["source"] for r in who + tbp})) or "rule",
                      overlap_level=basis, grade=grade, tier=tier, call=call, rule=rule,
                      resistance_level=lvl, evidence=evidence, flags=flags, notes=notes,
                      other_names=others)
            out.append(hit)
            for child in rdb.children(d):
                out.append(Hit(**{**hit.__dict__, "drug": child, "flags": list(flags),
                                  "notes": list(notes), "inherited_from": d}))
    return out, None
