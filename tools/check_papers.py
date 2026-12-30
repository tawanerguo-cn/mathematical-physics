#!/usr/bin/env python3
"""Read back typeset REVTeX papers with PyMuPDF. Run beside build_papers.py.

Example: python tools/check_papers.py --language all --work logs --report checks.json
Checks the final files; external websites are not fetched. The prose comparison is
a coverage check on extracted text. It is not a review of the mathematics.
"""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import unicodedata
from urllib.parse import unquote, urlsplit

import fitz

from build_papers import BLOB, add_selection, selected_papers


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def prose_words(text, lang):
    text = unicodedata.normalize("NFKC", text).lower()
    if lang == "zh":
        return Counter(re.findall(r"[\u3400-\u9fff]", text))
    # Join words hyphenated at a line break; ignore common short math symbols.
    text = re.sub(r"(?<=\w)-\s*\n(?=\w)", "", text)
    return Counter(re.findall(r"[a-z]{4,}", text))


def verify(paper, options):
    source = options.root / paper.path
    pdf = options.output / paper.pdf
    tex = pdf.with_suffix(".tex")
    issues = []
    notes = []
    data = {"id": paper.log_name, "source": paper.path.as_posix(),
            "pdf": paper.pdf.as_posix(), "errors": issues, "notes": notes}
    for file in (source, tex, pdf):
        if not file.exists():
            issues.append(f"Missing {file.name}")
    if issues:
        return data

    text = source.read_text(encoding="utf-8-sig")
    latex = tex.read_text(encoding="utf-8")
    data.update(source_sha256=sha(source), pdf_sha256=sha(pdf), tex_sha256=sha(tex),
                bytes=pdf.stat().st_size)
    if "{revtex4-2}" not in latex or r"\maketitle" not in latex:
        issues.append("Not a standalone REVTeX manuscript")
    if r"\begin{abstract}" not in latex or r"\end{abstract}" not in latex:
        issues.append("No abstract in TeX")
    expected_tags = re.findall(r"\\tag\{([^{}]+)\}", text)
    generated_tags = re.findall(r"\\paperequation\{([^{}]+)\}", latex)
    if generated_tags != expected_tags:
        issues.append("Source and TeX equation numbers differ")
    if len(set(expected_tags)) != len(expected_tags):
        issues.append("Duplicate equation numbers")
    internal = set(re.findall(r"\\hyperlink\{(sec-[0-9]+)\}", latex))
    sections = set(re.findall(r"\\hypertarget\{(sec-[0-9]+)\}", latex))
    if internal - sections:
        issues.append("Unresolved section links")
    if set(re.findall(r"\\cite\{([^}]+)\}", latex)) != set(re.findall(r"\\bibitem\{([^}]+)\}", latex)):
        issues.append("Citation and bibliography keys differ")
    data["tags"] = len(expected_tags)
    headings = re.findall(r"^#{1,4}\s+", text, re.M)
    expected_uris = {unquote(re.sub(r"\\([%#&])", r"\1", raw))
                     for raw in re.findall(r"\\href\{([^{}]+)\}", latex)}
    seen_uris, tags, strings, pages = set(), [], [], []
    if options.work:
        log = options.work / paper.log_name / "paper.log"
        if not log.is_file():
            issues.append("Missing compilation log")
        else:
            raw = log.read_text(encoding="utf-8", errors="replace")
            issues.extend(re.findall(r"^(?:! |Overfull |Missing character:|LaTeX Error:).*$", raw, re.M)[:8])
            if re.search(r"undefined (references|citations)|Citation .* undefined", raw, re.I):
                issues.append("Unresolved references in the TeX log")
            fits = [(int(i), round(float(limit) / float(w), 3)) for i, w, limit in
                    re.findall(r"PAPERFIT line=(\d+) width=([0-9.]+)pt limit=([0-9.]+)pt", raw)]
            if fits:
                data["fit"] = fits
                if min(scale for _, scale in fits) < 0.72:
                    notes.append("Inspect strongly reduced display or table")
    with fitz.open(pdf) as document:
        data["pages"] = len(document)
        toc = document.get_toc()
        data["bookmarks"] = len(toc)
        if len(toc) < len(headings) + 1:
            issues.append("Fewer bookmarks than headings and abstract")
        if not document.metadata.get("title"):
            issues.append("Missing PDF title")
        for i, page in enumerate(document, 1):
            # Force rendering even if all text, links and page boxes can be read.
            pix = page.get_pixmap(matrix=fitz.Matrix(.5, .5), colorspace=fitz.csGRAY)
            if min(pix.samples) > 220:
                issues.append(f"Blank raster on p. {i}")
            alltext = page.get_text()
            strings.append(alltext)
            pages.append(len(alltext.strip()))
            if "\ufffd" in alltext:
                issues.append(f"Replacement character on p. {i}")
            if pages[-1] < 4:
                issues.append(f"Blank page {i}")
            if pages[-1] < 75:
                notes.append(f"Short page {i}")
            words = page.get_text("words")
            if not any(w[4] == str(i) and w[1] > .90 * page.rect.height
                       and abs((w[0] + w[2]) / 2 - page.rect.width / 2) < 6 for w in words):
                issues.append(f"Missing centered footer on p. {i}")
            for x0, _, x1, _, word, *_ in words:
                if x0 < 42 or x1 > page.rect.width - 42:
                    issues.append(f"Text outside margins on p. {i}")
                    break
                # REVTeX preprint has a 6.5 inch text block on US letter paper.
                if abs(x1 - (page.rect.width / 2 + 233)) < 2 and re.fullmatch(r"\([0-9]+\.[0-9A-Z]+\)", word):
                    tags.append(word[1:-1])
            if any(s["color"] != 0 for block in page.get_text("dict")["blocks"]
                   if block["type"] == 0 for line in block["lines"] for s in line["spans"]):
                issues.append(f"Nonblack text on p. {i}")
            uris = {unquote(a["uri"]) for a in page.get_links() if a.get("uri")}
            if i == 1:
                if BLOB + paper.path.as_posix() not in uris:
                    issues.append("Title does not link to its Markdown source")
                if ("Abstract" if paper.language == "en" else "摘要") not in alltext:
                    issues.append("Title and abstract do not share the first page")
            seen_uris.update(uris)
    # Equations are right-aligned. Prose may also end with a parenthesized
    # equation reference, so look for the ordered sequence rather than equality.
    scan = iter(tags)
    if not all(tag in scan for tag in expected_tags):
        issues.append("Equation numbers missing in extracted PDF text")
    data["unique_uris"] = len(seen_uris)
    for uri in sorted(expected_uris - seen_uris):
        issues.append("Missing PDF link: " + uri)
    if not options.skip_local_targets:
        for uri in seen_uris:
            if uri.startswith(BLOB):
                file = urlsplit(uri[len(BLOB):]).path
                if not (options.root / file).exists() and not (options.output / file).exists():
                    issues.append("Missing repository link target: " + file)
    if "$" not in text:
        text = re.sub(r"\\\((.*?)\\\)|(?<!\\)\\\[([\s\S]*?)\\\]", " ", text)
    prose = re.sub(r"\$\$[\s\S]*?\$\$|\$[^$\n]*\$|\]\([^)\n]*\)", " ", text)
    required = prose_words(prose, paper.language)
    extracted = prose_words("\n".join(strings), paper.language)
    data["prose_coverage"] = round(sum((required & extracted).values()) / max(sum(required.values()), 1), 4)
    if data["prose_coverage"] < .94:
        issues.append("Low extracted prose coverage")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_selection(parser)
    parser.add_argument("--report", type=Path, help="Write machine-readable evidence")
    parser.add_argument("--only-built", action="store_true", help="Only inspect PDFs that exist")
    parser.add_argument("--skip-local-targets", action="store_true", help="For a partial source tree")
    options = parser.parse_args()
    results = []
    for paper in selected_papers(options):
        if options.only_built and not (options.output / paper.pdf).exists():
            continue
        try:
            item = verify(paper, options)
        except Exception as exc:
            item = {"id": paper.log_name, "errors": [str(exc)], "notes": []}
        results.append(item)
        if item["errors"] or item["notes"]:
            print(item["id"], item["errors"], item["notes"], flush=True)
    if not results:
        parser.error("No PDFs matched this selection")
    summary = {key: sum(d.get(key, 0) for d in results)
               for key in ("pages", "bytes", "tags", "bookmarks")}
    summary.update(checked=len(results), failed=sum(bool(d["errors"]) for d in results))
    if options.report:
        options.report.parent.mkdir(parents=True, exist_ok=True)
        options.report.write_text(json.dumps({"summary": summary, "papers": results},
                                             ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return int(bool(summary["failed"]))


if __name__ == "__main__":
    raise SystemExit(main())
