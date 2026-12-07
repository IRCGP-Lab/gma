"""Batch reinterpretation mode (§91; TASK terminal 2 step 11, 5-2): exclusion list enforcement, deterministic
evidence archive, stored read evidence and linkage. Synthetic data only."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pytest

from gma_core.batch.evidence import EV_COLS, LINK_COLS, StoredEvidence, pack, unpack
from gma_core.batch.exclusion import ExclusionError, check_sheet, load_exclusion, load_hold
from gma_core.errors import InputError
from gma_core.judge.phase import Var
from gma_core.samplesheet import read_sample_sheet


def _exclusion(root: Path) -> tuple[Path, str]:
    """Synthetic list in the format of the terminal 1 list v2: SHA256SUMS, an 'id' file, an 'id_type / value'
    file and a file without IDs (correspondence hold list); version = SHA-256 of SHA256SUMS (§92 D1)."""
    d = root / "excl"
    d.mkdir()
    (d / "ids.tsv").write_text("id\tid_type\tset\nEXCL-SYNTH-0001\tbiosample\tS\n")
    (d / "values.tsv").write_text("id_type\tvalue\nsra_run\texcl-synth-0002\n")
    (d / "hold_list.tsv").write_text("set\tstrain_or_label\nS\tNOT-AN-ID\n")
    sums = "".join(f"{hashlib.sha256((d / f).read_bytes()).hexdigest()}  {f}\n"
                   for f in ("ids.tsv", "values.tsv", "hold_list.tsv"))
    (d / "SHA256SUMS").write_text(sums)
    return d, hashlib.sha256((d / "SHA256SUMS").read_bytes()).hexdigest()


def _sheet(root: Path, name: str, rows: list[str], cols: str = "sample_id\tv1_output_dir\taliases") -> Path:
    p = root / name
    p.write_text(cols + "\n" + "".join(r + "\n" for r in rows))
    return p


def test_exclusion_list_enforced(tmp_path: Path) -> None:
    d, sha = _exclusion(tmp_path)
    with pytest.raises(ExclusionError, match="differs from --exclusion-list-version"):
        load_exclusion(d, "0" * 64)
    excl = load_exclusion(d, sha)
    assert excl.ids == {"excl-synth-0001", "excl-synth-0002"} and excl.record()["ids"] == 2
    assert [f["use"] for f in excl.record()["files"]] == ["ids", "ids", "not an ID file"]
    v1 = str(tmp_path)
    ok = read_sample_sheet(_sheet(tmp_path, "batch.tsv", [f"S1\t{v1}\tX1;X2", f"S2\t{v1}\t"]), "batch")
    check_sheet(ok, excl)
    bad = read_sample_sheet(
        _sheet(tmp_path, "batch2.tsv", [f"S1\t{v1}\t", f"S3\t{v1}\tEXCL-synth-0002"]), "batch"
    )
    with pytest.raises(
        ExclusionError, match="1 sample\\(s\\) of batch2.tsv are on the exclusion list \\(line 3\\)"
    ):
        check_sheet(bad, excl)
    hold = read_sample_sheet(_sheet(tmp_path, "tbgpdb_hold_v5.tsv", [f"S1\t{v1}\t"]), "batch")
    with pytest.raises(ExclusionError, match="hold sheets are not accepted"):
        check_sheet(hold, excl)
    status = read_sample_sheet(
        _sheet(tmp_path, "b3.tsv", [f"S1\t{v1}\thold"], cols="sample_id\tv1_output_dir\tstatus"), "batch"
    )
    with pytest.raises(ExclusionError, match="status hold"):
        check_sheet(status, excl)
    (d / "ids.tsv").write_text("id\nEXCL-SYNTH-0001\n")  # a list file changed after SHA256SUMS
    with pytest.raises(ExclusionError, match="ids.tsv missing or its SHA-256 differs from SHA256SUMS"):
        load_exclusion(d, sha)


def test_archive_is_deterministic() -> None:
    members = {"b/x.tsv": b"x\n", "a/y.tsv.gz": gzip.compress(b"y\n", mtime=0), "EVIDENCE.json": b"{}\n"}
    one, two = pack(members), pack(dict(reversed(list(members.items()))))
    assert one == two and one[4:8] == b"\x00\x00\x00\x00"  # same bytes in any order; gzip mtime 0


def test_archive_round_trip(tmp_path: Path) -> None:
    members = {"8_Kraken2/S1.species_call.tsv": b"field\tvalue\n", "EVIDENCE.json": b"{}\n"}
    p = tmp_path / "S1.evidence.tar.gz"
    p.write_bytes(pack(members))
    assert unpack(p) == members


def test_stored_evidence(tmp_path: Path) -> None:
    ev = tmp_path / "ev.tsv"
    ev.write_text(
        "\t".join(EV_COLS) + "\n" + "761155\tC\tT\t40\t2\t38\t20\t20\t1\t1\t0.4615384615384615\t3\t-0.5\n"
    )
    lk = tmp_path / "lk.tsv"
    lk.write_text("\t".join(LINK_COLS) + "\n" + "761155\tC\tT\t761160\tA\tG\t12\t0\t38\t0.95\t-\n")
    s = StoredEvidence(ev, lk, 2000)
    e = s.stored_evidence(761155, "C", "T")
    assert (e.alt_reads, e.strand_p, e.delta_bq, e.delta_nm) == (40, 0.4615384615384615, 3, -0.5)
    assert isinstance(e.delta_bq, int) and isinstance(e.delta_nm, float)  # exact types (repr round trip)
    assert s.stored_linkage(Var(761155, "C", "T"), Var(761160, "A", "G")).spanning == 12
    far = s.stored_linkage(Var(761155, "C", "T"), Var(770000, "A", "G"))
    assert (far.spanning, far.lof_absent) == (0, 0)  # no read through two sites this far apart
    with pytest.raises(InputError, match="not in the evidence layer"):
        s.stored_linkage(Var(761160, "A", "G"), Var(761155, "C", "T"))
    with pytest.raises(InputError, match="not in the evidence layer"):
        s.stored_evidence(1, "A", "G")


def test_hold_sheet_samples_refused(tmp_path: Path) -> None:
    """PI 2026-11-24 (TB-GPDB v5): the batch mode refuses the samples of the hold sheets as well as the
    exclusion list IDs (17 of the 67 v5 hold samples are name-match holds, not on the list): sample_id or
    alias of the hold sheet, the same BAM, or the same v1 folder with the same v1 sample name under another
    sample_id; a v1 folder alone is not a match (a GMA 1.1.6 output folder holds a whole batch: TB-GPDB v6
    ready samples share folders with hold samples); each sheet pinned by its SHA-256."""
    d, sha = _exclusion(tmp_path)
    excl = load_exclusion(d, sha)
    v1a, v1b, v1c = (tmp_path / n for n in ("v1a", "v1b", "v1c"))
    holddir = tmp_path / "frozen"
    holddir.mkdir()
    h1 = _sheet(holddir, "engine_sheet_v1dir_hold.tsv", [f"HOLD-SYNTH-1\t{v1a}"],
                cols="sample_id\tv1_output_dir")
    h2 = _sheet(holddir, "engine_sheet_bam_hold.tsv", [f"HOLD-SYNTH-1\t{v1a}/x.bam\t{v1a}/x.bam.bai"],
                cols="sample_id\tbam\tbai")
    shas = [hashlib.sha256(p.read_bytes()).hexdigest() for p in (h1, h2)]
    with pytest.raises(ExclusionError, match="differs from --hold-sheet-sha256"):
        load_hold([h1, h2], [shas[0], "0" * 64])
    with pytest.raises(ExclusionError, match="1 --hold-sheet but 2"):
        load_hold([h1], shas)
    hold = load_hold([h1, h2], shas)
    assert hold.ids == {"hold-synth-1"} and len(hold.paths) == 2 and len(hold.v1_samples) == 1
    assert [r["rows"] for r in hold.record()] == [1, 1]
    cols = "sample_id\tv1_output_dir\tbam\taliases\tv1_sample_name"
    ok = read_sample_sheet(  # S7: another sample of the hold sample's batch folder (same folder, other name)
        _sheet(tmp_path, "b_ok.tsv", [f"S1\t{v1b}\t\t\t", f"S2\t{v1c}\t\tX9\t", f"S7\t{v1a}\t\t\t"], cols),
        "batch",
    )
    check_sheet(ok, excl, hold)
    for name, row, line in (
        ("b_id.tsv", f"hold-synth-1\t{v1b}\t\t\t", 2),  # sample_id (case ignored)
        ("b_alias.tsv", f"S3\t{v1b}\t\tA1;HOLD-SYNTH-1\t", 2),  # alias
        ("b_dir.tsv", f"S4\t{v1a}/\t\t\tHOLD-SYNTH-1", 2),  # same v1 folder and v1 name, other sample_id
        ("b_bam.tsv", f"S5\t{v1b}\t{v1a}/x.bam\t\t", 2),  # same BAM
    ):
        bad = read_sample_sheet(_sheet(tmp_path, name, [row], cols), "batch")
        msg = f"1 sample\\(s\\) of {name} are in a hold sheet .*line {line}"
        with pytest.raises(ExclusionError, match=msg):
            check_sheet(bad, excl, hold)
    ev = read_sample_sheet(
        _sheet(tmp_path, "ev.tsv", [f"S6\t{tmp_path}/S6.evidence.tar.gz\tHOLD-SYNTH-1"],
               cols="sample_id\tevidence\taliases"), "evidence"
    )
    with pytest.raises(ExclusionError, match="are in a hold sheet"):
        check_sheet(ev, excl, hold)


def test_evidence_record_normalisation(tmp_path: Path) -> None:
    """§92 D10: input paths in EVIDENCE.json are real paths, with their case kept (2.2.1: no mount-name
    rule); the engine record leaves out the work-tree listing (kept in the run manifest)."""
    from gma_core.batch.evidence import ENGINE_KEYS_NOT_ARCHIVED, normalized_path

    real = tmp_path / "Real_Mount"
    real.mkdir()
    (real / "X.bam").write_text("x")
    (tmp_path / "farm").symlink_to(real)
    assert normalized_path(str(tmp_path / "farm" / "X.bam")) == str((real / "X.bam").resolve())
    assert normalized_path(str(real / "X.bam")).endswith("/Real_Mount/X.bam")
    assert set(ENGINE_KEYS_NOT_ARCHIVED) == {"git_status_porcelain", "git_untracked", "git_dirty"}


def test_archived_resources_leave_out_scheduling() -> None:
    """Gate (f): the archive must not depend on --jobs; stage concurrency limits (§95) are not archived."""
    from gma_core.batch.evidence import RESOURCE_KEYS_NOT_ARCHIVED, archived_resources

    jobs8 = {"gma_rdb": {"version": "x"}, "stage_limits": {"ani": 8, "kraken2": 4},
             "reference": {"name": "r"}}
    jobs2 = {**jobs8, "stage_limits": {"ani": 2, "kraken2": 2}}
    assert archived_resources(jobs8) == archived_resources(jobs2) == {"gma_rdb": {"version": "x"},
                                                                       "reference": {"name": "r"}}
    assert list(archived_resources(jobs8)) == ["gma_rdb", "reference"]
    assert RESOURCE_KEYS_NOT_ARCHIVED == ("stage_limits",)
