"""H1 option 2 reference panel (v2.1; PI 11-29 pm 3): the gma_sdb genome chosen per listed species
(species.competitive.SELECTION_RULE) and the reference folder named by the list and the chosen genomes, so
that another list in the same output folder builds its own index. Synthetic gma_sdb tables and genomes; the
bwa index call is replaced by a stub (no tools). No sample data.
"""

from __future__ import annotations

import gzip
import hashlib
import os
from pathlib import Path

import pytest

from gma_core.species import competitive as cp

COLS = ["ref_id", "species", "subspecies", "taxid", "ref_status", "assembly_level", "genome_path",
        "genome_sha256", "ani_use", "qc_flags"]


def _genome(root: Path, ref_id: str, contigs: int) -> tuple[str, str]:
    rel = f"genomes/{ref_id}.fna.gz"
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as h:
        for i in range(contigs):
            h.write(f">{ref_id}_c{i}\n{'ACGT' * 5}\n")
    return rel, hashlib.sha256(path.read_bytes()).hexdigest()


def _sdb(root: Path, rows: list[tuple[str, str, str, str, str, str, int]]) -> Path:
    """rows: ref_id, species, subspecies, ref_status, assembly_level, qc_flags, contigs."""
    lines = ["\t".join(COLS)]
    for ref_id, species, sub, status, level, flags, contigs in rows:
        rel, sha = _genome(root, ref_id, contigs)
        lines.append("\t".join([ref_id, species, sub, "1", status, level, rel, sha, "yes", flags]))
    (root / "references.tsv").write_text("\n".join(lines) + "\n")
    return root


def _pick(tmp_path: Path, rows, species: str = "Mycobacterium alpha") -> cp.PanelRef:
    return cp.panel_references(_sdb(tmp_path, rows), [species])[0]


A = "Mycobacterium alpha"


def test_species_level_row_first(tmp_path: Path) -> None:
    ref = _pick(tmp_path, [("R2", A, "subsp. alpha", "type", "Complete", "", 1),
                           ("R1", A, "", "type", "Scaffold", "", 40)])
    assert (ref.ref_id, ref.subspecies) == ("R1", "")
    assert ref.sha256 == hashlib.sha256((tmp_path / "genomes" / "R1.fna.gz").read_bytes()).hexdigest()
    assert ref.entry() == f"{A}|R1|{ref.sha256}"


def test_nominate_subspecies_before_other_subspecies(tmp_path: Path) -> None:
    # the M. fortuitum case: the first row is another subspecies (Scaffold), the nominate one is Complete
    ref = _pick(tmp_path, [("R1", A, "subsp. beta", "type", "Complete", "", 1),
                           ("R2", A, "subsp. alpha", "type", "Scaffold", "", 83)])
    assert (ref.ref_id, ref.subspecies) == ("R2", "subsp. alpha")


def test_order_within_a_tier(tmp_path: Path) -> None:
    status = _pick(tmp_path / "s", [("R1", A, "subsp. beta", "non_type_reference", "Complete", "", 1),
                                    ("R2", A, "subsp. gamma", "type", "Contig", "", 90)])
    assert status.ref_id == "R2"  # type before non-type
    level = _pick(tmp_path / "l", [("R1", A, "", "type", "Scaffold", "", 1),
                                   ("R2", A, "", "type", "Complete", "", 5)])
    assert level.ref_id == "R2"  # Complete before Scaffold
    flags = "fragmented_assembly,qc_its_not_resolved"
    frag = _pick(tmp_path / "f", [("R1", A, "", "type", "Contig", flags, 2),
                                  ("R2", A, "", "type", "Contig", "qc_its_not_resolved", 9)])
    assert frag.ref_id == "R2"  # no fragmented_assembly flag first
    contigs = _pick(tmp_path / "c", [("R1", A, "", "type", "Scaffold", "", 7),
                                     ("R2", A, "", "type", "Scaffold", "", 3)])
    assert contigs.ref_id == "R2"  # fewer contigs
    tie = _pick(tmp_path / "t", [("R9", A, "", "type", "Scaffold", "", 3),
                                 ("R3", A, "", "type", "Scaffold", "", 3)])
    assert tie.ref_id == "R3"  # then ref_id


def test_refused_names(tmp_path: Path) -> None:
    root = _sdb(tmp_path, [("R1", A, "", "type", "Complete", "", 1),
                           ("M1", "Mycobacterium tuberculosis", "", "mtbc_reference", "Complete", "", 1),
                           ("M2", "Mycobacterium tuberculosis", "variant bovis", "type", "Scaffold", "", 1)])
    with pytest.raises(ValueError, match="no gma_sdb reference"):
        cp.panel_references(root, ["Mycobacterium omega"])
    with pytest.raises(ValueError, match="MTBC species"):
        cp.panel_references(root, ["Mycobacterium tuberculosis"])
    with pytest.raises(ValueError, match="listed twice"):
        cp.panel_references(root, [A, A])


def test_default_panel_on_the_pinned_gma_sdb() -> None:
    """gma_sdb 2.0.0-rc3: only M. fortuitum changes against the 2.1 development rule (first row ->
    subsp. fortuitum, Complete); the other ten species keep their species-level row."""
    res = os.environ.get("GMA_V2_RESOURCES")
    root = Path(res or "-") / "gma_sdb_2.0.0-rc3"
    if not (root / "references.tsv").is_file():
        pytest.skip("pinned gma_sdb not present")
    refs = cp.panel_references(root, list(cp.PANEL_DEFAULT))
    picked = {r.species: (r.ref_id, r.subspecies) for r in refs}
    assert picked["Mycobacterium fortuitum"] == ("GCF_022179545.1", "subsp. fortuitum")
    assert all(sub == "" for sp, (_, sub) in picked.items() if sp != "Mycobacterium fortuitum")
    assert picked["Mycobacterium avium"][0] == "GCF_042658145.1"
    assert all(len(r.sha256) == 64 for r in refs)


# --- reference folder per list (PI 11-29 pm 3 1b) ---------------------------------------------------------


class Indexer:
    """Stands in for 'bwa index': writes the index files and counts the calls."""

    def __init__(self) -> None:
        self.calls: list[Path] = []

    def __call__(self, argv: list, name: str) -> None:
        assert argv[:2] == ["bwa", "index"] and name == "bwa_index"
        fa = Path(argv[2])
        self.calls.append(fa)
        for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            Path(str(fa) + ext).write_text(f"index of {fa.read_text().count('>')} contigs\n")


@pytest.fixture
def world(tmp_path: Path) -> dict:
    h37rv = tmp_path / "h37rv.fa"
    h37rv.write_text(">NC_000962.3\n" + "ACGT" * 30 + "\n")
    sdb = _sdb(tmp_path / "sdb", [("R1", A, "", "type", "Complete", "", 1),
                                  ("R2", "Mycobacterium beta", "", "type", "Complete", "", 2),
                                  ("R3", "Mycobacterium beta", "subsp. beta", "type", "Complete", "", 1)])
    return dict(h37rv=h37rv, sdb=sdb, root=tmp_path / "out" / "coinfection" / "reference")


def test_same_list_reuses_the_index(world) -> None:
    run = Indexer()
    panel = cp.panel_references(world["sdb"], [A])
    first = cp.ensure_reference(world["root"], world["h37rv"], panel, run)
    assert first.fasta.parent == world["root"] / first.key and len(first.key) == cp.KEY_LENGTH
    assert (first.fasta.parent / "competitive.done").read_text().strip() == first.sha256
    assert first.sha256 == hashlib.sha256(first.fasta.read_bytes()).hexdigest()
    text = (first.fasta.parent / "panel.tsv").read_text()
    assert text.splitlines()[0] == f"selection_rule\t{cp.SELECTION_RULE}"
    assert text.splitlines()[2] == f"NTM\t{A}\tR1\t{panel[0].sha256}"
    again = cp.ensure_reference(world["root"], world["h37rv"], cp.panel_references(world["sdb"], [A]), run)
    assert again == first and len(run.calls) == 1


def test_changed_list_in_the_same_output_folder_builds_a_new_index(world) -> None:
    """The 2.1 development defect: a second run in the same output folder with another
    coinfection.ntm_reference_species reused the first index. Now every list has its own folder."""
    run = Indexer()
    one = cp.ensure_reference(world["root"], world["h37rv"], cp.panel_references(world["sdb"], [A]), run)
    before = {p.name: p.read_bytes() for p in one.fasta.parent.iterdir()}
    two = cp.ensure_reference(world["root"], world["h37rv"],
                              cp.panel_references(world["sdb"], [A, "Mycobacterium beta"]), run)
    assert two.key != one.key and two.sha256 != one.sha256 and len(run.calls) == 2
    headers = [x for x in two.fasta.read_text().splitlines() if x.startswith(">")]
    assert headers == [">MTB|NC_000962.3", f">NTM|{A.replace(' ', '_')}|R1|R1_c0",
                       ">NTM|Mycobacterium_beta|R2|R2_c0", ">NTM|Mycobacterium_beta|R2|R2_c1"]
    assert (two.fasta.parent / "competitive.fa.bwt").read_text() == "index of 4 contigs\n"
    assert {p.name: p.read_bytes() for p in one.fasta.parent.iterdir()} == before  # first folder untouched
    # back to the first list: its index is used again, nothing is built
    back = cp.ensure_reference(world["root"], world["h37rv"], cp.panel_references(world["sdb"], [A]), run)
    assert back == one and len(run.calls) == 2


def test_key_follows_the_chosen_genomes_and_h37rv(world) -> None:
    run = Indexer()
    panel = cp.panel_references(world["sdb"], [A])
    base = cp.ensure_reference(world["root"], world["h37rv"], panel, run)
    other_genome = [cp.PanelRef(A, "R1", panel[0].path, "0" * 64)]  # same list, another chosen genome
    assert cp.ensure_reference(world["root"], world["h37rv"], other_genome, run).key != base.key
    h2 = world["h37rv"].with_name("h37rv_b.fa")
    h2.write_text(world["h37rv"].read_text().replace("ACGT", "ACGA", 1))
    assert cp.ensure_reference(world["root"], h2, panel, run).key != base.key
    assert len(run.calls) == 3


def test_folder_whose_record_differs_is_refused(world) -> None:
    run = Indexer()
    panel = cp.panel_references(world["sdb"], [A])
    built = cp.ensure_reference(world["root"], world["h37rv"], panel, run)
    (built.fasta.parent / "panel.tsv").write_text("edited\n")
    with pytest.raises(ValueError, match="panel.tsv differs"):
        cp.ensure_reference(world["root"], world["h37rv"], panel, run)
