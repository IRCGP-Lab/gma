"""PDF of the report (v2.2 report layer; layout spec 1): the same HTML, printed by WeasyPrint with its print
CSS.

Determinism (docs/plans/V2_2_REPORT_ENV_REQUIREMENTS.md 4; the same run folder gives the same PDF bytes):
  fonts       fontconfig sees only the package font folder (report/assets/fonts, Liberation): a fonts.conf
              in a private temporary folder and FONTCONFIG_FILE set before WeasyPrint is loaded, so the
              system fonts of the machine do not matter (no font package is needed under WSL)
  times       the PDF creation and modification times are the HTML <meta name="dcterms.created"> and
              dcterms.modified values: the run end (report.content document_time), not the time of
              printing. WeasyPrint subsets the embedded fonts with fontTools, which stamps each font's
              head.modified with the current time unless SOURCE_DATE_EPOCH is set: it is set to the same
              document time while the PDF is written (and restored after)
  identifier  the PDF document ID is the first 32 hex digits of the SHA-256 of the HTML
The temporary folder (fonts.conf and the fontconfig cache) is removed when the command ends; nothing is left
in the run folder but the reports.
"""

from __future__ import annotations

import calendar
import hashlib
import logging
import os
import re
import time
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from ..errors import ConfigError

FONTS_CONF = ('<?xml version="1.0"?>\n<!DOCTYPE fontconfig SYSTEM "fonts.dtd">\n'
              "<fontconfig><dir>{fonts}</dir><cachedir>{cache}</cachedir></fontconfig>\n")
_CREATED = re.compile(r'<meta name="dcterms\.created" content="(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d)Z">')


@contextmanager
def _env(name: str, value: str):
    before = os.environ.get(name)
    os.environ[name] = value
    try:
        yield
    finally:
        if before is None:
            os.environ.pop(name, None)
        else:
            os.environ[name] = before


@contextmanager
def isolated_fonts():
    """FONTCONFIG_FILE for the package fonts only, for the duration of the block (set before WeasyPrint is
    imported; the previous value is restored)."""
    from .html import assets_dir
    with TemporaryDirectory(prefix="gma_report_fonts_") as tmp:
        conf = Path(tmp) / "fonts.conf"
        conf.write_text(FONTS_CONF.format(fonts=assets_dir() / "fonts", cache=Path(tmp) / "cache"),
                        encoding="utf-8")
        with _env("FONTCONFIG_FILE", str(conf)):
            yield conf


def pdf_identifier(html: str) -> bytes:
    return hashlib.sha256(html.encode("utf-8")).hexdigest()[:32].encode("ascii")


def document_epoch(html: str) -> int:
    """The document time of the report (dcterms.created, UTC) as seconds since 1970."""
    m = _CREATED.search(html)
    if m is None:
        raise ConfigError("report HTML without its dcterms.created time")
    return calendar.timegm(time.strptime(m.group(1), "%Y-%m-%dT%H:%M:%S"))


def write_pdf(html: str, dest: Path) -> Path:
    """Print the report HTML to dest (call inside isolated_fonts)."""
    try:
        from weasyprint import HTML
    except ImportError as exc:  # the engine environment (lock) has WeasyPrint; another one may not
        raise ConfigError("PDF reports need WeasyPrint (engine environment lock); use --format html") from exc
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    log = logging.getLogger("weasyprint")  # CSS the printer ignores (screen-only rules): not for the user
    level = log.level
    log.setLevel(logging.ERROR)
    try:
        with _env("SOURCE_DATE_EPOCH", str(document_epoch(html))):  # font head.modified (fontTools)
            HTML(string=html).write_pdf(str(dest), pdf_identifier=pdf_identifier(html))
    finally:
        log.setLevel(level)
    return dest
