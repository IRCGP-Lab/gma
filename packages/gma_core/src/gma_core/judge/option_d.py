"""F13 option D (§84; engine default for WGS and Hyb, §85).

At WHO Group 1-2 catalogue variants and the F13 positions:
  - R side: a record of the recall (variants table source 'recall': the v1 calling block without its
    DP conditions, interpret.stages.PileupStage) is kept only when it is a WHO Group 1-2 R hit
    (whov3 catalogue and rules), fixed (VAF >= f13_option_d.r_min_vaf), with alt fragments >=
    f13_option_d.r_min_alt_fragments and depth >= f13_option_d.r_min_dp (F13 depth of the record:
    an indel the depth of its anchor position, otherwise the lowest depth over its positions; the
    record depth where the F13 table has no position). At or below the assay threshold (gma_rdb
    low_depth_min_dp_<assay>) the variant gets the note 'Low depth (DP=<x>)'. Every other recall
    record is dropped: other variants keep the v1 filter.
  - absence side: an F13 position is assessable from depth f13_option_d.absence_min_dp (DP >= value),
    the core positions (Group 1, RRDR) and the LoF gene supplement included.
Structure (§84): the absence depth is at least the R-side minimum (absence_min_dp >= r_min_dp);
otherwise the setting is a configuration error (structure_error). Amp: off in v2.0 (§85).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

DECISION_COLUMNS = ["pos", "ref", "alt", "names", "group12_r", "depth", "depth_source", "vaf",
                    "alt_fragments", "decision", "note"]


@dataclass(frozen=True)
class OptionD:
    r_min_dp: int
    r_min_alt_fragments: int = 4
    r_min_vaf: float = 0.75
    absence_min_dp: int = 10

    def low_depth_r(self, dp: int, vaf: float, alt_fragments: int) -> bool:
        return dp >= self.r_min_dp and vaf >= self.r_min_vaf and alt_fragments >= self.r_min_alt_fragments

    def absence_min_dp_exclusive(self) -> int:
        """The F13 threshold value for 'assessable when DP > value' (count_drug)."""
        return self.absence_min_dp - 1


def low_depth_note(dp: int) -> str:
    return f"Low depth (DP={dp})"


LOW_DEPTH_PREFIX = "Low depth (DP="


def structure_error(r_min_dp: int, absence_min_dp: int) -> str | None:
    """§84: the absence depth must not be below the R-side DP minimum."""
    if absence_min_dp < r_min_dp:
        return (f"f13_option_d.absence_min_dp ({absence_min_dp}) is below f13_option_d.r_min_dp "
                f"({r_min_dp}): the absence depth must be at least the R-side minimum")
    return None


def record_depth(pos: int, ref: str, alt: str, depth: Mapping[int, int], fallback: int) -> tuple[int, str]:
    """F13 depth of a record (as scripts/f13_option_d.py depth_of) and its source."""
    ps = [pos] if len(ref) != len(alt) else list(range(pos, pos + len(ref)))
    if all(p in depth for p in ps):
        return min(depth[p] for p in ps), "f13"
    return fallback, "record"


def decide(od: OptionD, group12_r: list[str], dp: int, vaf: float, alt_fragments: int,
           assay_min_dp: int) -> tuple[bool, str, str]:
    """(keep, decision, note) of one recall record; assay_min_dp: 'assessable when DP > value'."""
    if not group12_r:
        return False, "dropped: not a WHO Group 1-2 R variant", "-"
    if vaf < od.r_min_vaf:
        return False, "dropped: VAF below f13_option_d.r_min_vaf", "-"
    if alt_fragments < od.r_min_alt_fragments:
        return False, "dropped: alt fragments below f13_option_d.r_min_alt_fragments", "-"
    if dp < od.r_min_dp:
        return False, "dropped: depth below f13_option_d.r_min_dp", "-"
    if dp <= assay_min_dp:
        return True, "R (low depth)", low_depth_note(dp)
    return True, "R", "-"
