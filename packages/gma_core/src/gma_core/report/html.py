"""Report HTML (v2.2 report layer; layout spec v1, PI 2026-12-01).

One self-contained HTML file per sample: the template `templates/report.html.j2` filled with the content of
`content.sample_report`, the shipped OFL fonts (Liberation Sans / Mono, `assets/fonts/`) embedded as WOFF
subsets of the characters the page uses, no external resource. The same file is the input of the PDF
(print CSS). The output depends only on the content: no clock is read here, so the same run folder gives the
same bytes (the time shown and the document time come from the content).
"""

from __future__ import annotations

import base64
import io
from importlib import resources
from pathlib import Path

from jinja2 import Environment, StrictUndefined

from .content import RunOutputs, SampleReport, sample_report

STATE_NAMES = {"R": "Resistant", "S": "Susceptible", "U": "Uncertain significance", "NA": "Not assessable"}

# (CSS family, weight, style, file under assets/fonts/)
FONT_FACES = (
    ("GMA Sans", 400, "normal", "LiberationSans-Regular.ttf"),
    ("GMA Sans", 700, "normal", "LiberationSans-Bold.ttf"),
    ("GMA Sans", 400, "italic", "LiberationSans-Italic.ttf"),
    ("GMA Sans", 700, "italic", "LiberationSans-BoldItalic.ttf"),
    ("GMA Mono", 400, "normal", "LiberationMono-Regular.ttf"),
    ("GMA Mono", 700, "normal", "LiberationMono-Bold.ttf"),
)
# always in the subsets, whatever the page shows (digits, Latin letters, the punctuation of the template)
BASE_CHARS = "".join(chr(c) for c in range(0x20, 0x7F)) + "×≥≤–—·→…°µ"


def assets_dir() -> Path:
    return Path(str(resources.files("gma_core.report") / "assets"))


def _template_text() -> str:
    return (resources.files("gma_core.report") / "templates" / "report.html.j2").read_text(encoding="utf-8")


def _environment() -> Environment:
    return Environment(autoescape=True, undefined=StrictUndefined, keep_trailing_newline=True,
                       trim_blocks=False, lstrip_blocks=False)


def subset_woff(font_path: Path, text: str) -> bytes:
    """A WOFF (zlib) subset of one font file with the glyphs of `text`. Deterministic: no timestamp is
    recalculated, so the same font and text give the same bytes."""
    from fontTools import subset  # fonttools is a WeasyPrint dependency in the v2.2 environment

    opts = subset.Options()
    opts.flavor = "woff"
    opts.recalc_timestamp = False
    opts.notdef_outline = True
    opts.name_IDs = ["*"]  # keep the copyright, licence and font names of the OFL font
    opts.name_languages = ["*"]
    opts.drop_tables += ["FFTM"]  # FontForge timestamps: not needed for rendering
    font = subset.load_font(str(font_path), opts)
    sub = subset.Subsetter(opts)
    sub.populate(text=text)
    sub.subset(font)
    buf = io.BytesIO()
    subset.save_font(font, buf, opts)
    return buf.getvalue()


def font_css(text: str, fonts: Path | None = None) -> str:
    fonts = fonts or assets_dir() / "fonts"
    chars = "".join(sorted(set(text) | set(BASE_CHARS)))
    out = []
    for family, weight, style, name in FONT_FACES:
        data = base64.b64encode(subset_woff(fonts / name, chars)).decode("ascii")
        out.append(f"@font-face{{font-family:'{family}';font-weight:{weight};font-style:{style};"
                   f"src:url(data:font/woff;base64,{data}) format('woff')}}")
    return "\n".join(out)


def render_html(report: SampleReport, embed_fonts: bool = True) -> str:
    """The page; fonts subset to its characters (the inlined read viewer script is left out of that set)."""
    from .viewer import MAX_FRAGMENTS, igv_js
    template = _environment().from_string(_template_text())
    values = {"d": report.data, "state_names": STATE_NAMES, "max_fragments": MAX_FRAGMENTS}
    page = template.render(font_css="", igv_js="", **values)
    script = igv_js() if report.data.get("viewer", {}).get("available") else ""
    if not embed_fonts:
        return template.render(font_css="", igv_js=script, **values)
    return template.render(font_css=font_css(page), igv_js=script, **values)


def sample_html(run: RunOutputs, sample: str, report_version: str) -> str:
    return render_html(sample_report(run, sample, generated="", report_version=report_version))


def write_html(run: RunOutputs, sample: str, dest: Path, report_version: str,
               html: str | None = None) -> Path:
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    text = html if html is not None else sample_html(run, sample, report_version)
    dest.write_text(text, encoding="utf-8")
    return dest
