"""Render citations in the preprints from checked source links.

Every bibliography entry is embedded in its paper. No BibTeX run, network
access or external bibliography file is required to compile a paper.
"""

import json
from pathlib import Path
import re
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
PREFIX = "https://github.com/tawanerguo-cn/mathematical-physics/blob/main/"
REFERENCES = json.loads((ROOT / "references" / "bibliography.json").read_text(encoding="utf-8"))


def local_papers():
    results = {}
    for catalogue in ("catalogue.json", "catalogue.en.json"):
        groups = json.loads((ROOT / "preprints" / catalogue).read_text(encoding="utf-8"))
        for family in groups:
            for index, data in enumerate(family["papers"], 1):
                key = family["id"] + "-" + str(index).zfill(2)
                path = family["path"] + "/" + data["file"]
                results[path] = (key, data["title"])
    return results


PAPERS = local_papers()


def href_end(tex, start):
    # Skip over nested text commands and escaped braces inside a link label.
    depth = 1
    pos = start
    while pos < len(tex) and depth:
        if tex[pos] == "\\":
            pos += 2
            continue
        if tex[pos] == "{":
            depth += 1
        elif tex[pos] == "}":
            depth -= 1
        pos += 1
    if depth:
        raise ValueError("Unbalanced LaTeX link")
    return pos


def words(text):
    chars = {c: "\\" + c for c in "&%#_{}"}
    chars.update({"~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
                  "\\": r"\textbackslash{}"})
    parts = re.split(r"(\$[^$\n]*\$)", text)
    return "".join(part if n % 2 else part.translate(str.maketrans(chars))
                   for n, part in enumerate(parts))


def unescape_url(tex):
    return re.sub(r"\\([%#&_])", r"\1", tex)


def entry_for(url, target, paper):
    record = REFERENCES.get(url)
    if record:
        author, title = words(record["authors"]), words(record["title"])
        identifier = record["identifier"]
        year = words(str(record["year"]))
        label = r"\emph{" + title + "}"
        if identifier:
            label += r", \href{" + target + "}{" + words(identifier) + "}"
        else:
            label = r"\href{" + target + "}{" + label + "}"
        return ("ext", author, title, year), f"{author}, {label} ({year})."
    if url.startswith(PREFIX):
        linked = PAPERS.get(unquote(url[len(PREFIX):].split("#")[0]))
        if linked and linked[0] != paper.key:
            key, title = linked
            name = "Mathematical Physics, manuscript" if paper.language == "en" else "数学物理手稿集，主文"
            label = r"\href{" + target + r"}{\emph{" + words(title) + r"}}"
            return ("local", key), f"{label}, {name} {key} (2026)."
    return None


def finalize_tex(paper, tex):
    """Move navigation links outside the argument and cite sources in order."""
    marker = r"\thispagestyle{plain}"
    top, sep, body = tex.partition(marker)
    if not sep:
        raise ValueError("Missing front matter")
    body, _, _ = body.rpartition(r"\end{document}")
    nav = []
    paragraphs = []
    for paragraph in body.strip().split("\n\n"):
        if paragraph.startswith(r"\href{") and "·" in paragraph:
            # A navigation row consists entirely of links and separators.
            rest = paragraph
            while rest.startswith(r"\href{"):
                match = re.match(r"\\href\{[^{}]*\}\{", rest)
                if not match:
                    break
                rest = rest[href_end(rest, match.end()):]
                rest = re.sub(r"^(?:\s|·|\\quad\{\})+", "", rest)
            if not rest:
                nav.append(paragraph)
                continue
        paragraphs.append(paragraph)
    body = "\n\n".join(paragraphs)
    if nav:
        name = "Supplemental material" if paper.language == "en" else "补充材料"
        body += "\n\n" + r"\section*{" + name + "}\n"
        join = ". " if paper.language == "en" else "。"
        for line in nav:
            body += re.sub(r"(?:\s|\\quad\{\})*·(?:\s|\\quad\{\})*", join, line) + join + "\n"
    entries, numbers = [], {}
    pieces = []
    pos = 0
    for match in re.finditer(r"\\href\{([^{}]+)\}\{", body):
        if match.start() < pos:
            continue
        url = unescape_url(match[1])
        item = entry_for(url, match[1], paper)
        if not item:
            continue
        ident, display = item
        if ident not in numbers:
            number = len(numbers) + 1
            numbers[ident] = number
            entries.append(r"\bibitem{ref" + str(number) + "}" + "\n" + display)
        end = href_end(body, match.end())
        pieces.append(body[pos:end])
        pieces.append(r"~\cite{ref" + str(numbers[ident]) + "}")
        pos = end
    pieces.append(body[pos:])
    content = "".join(pieces).strip()
    if entries:
        content += "\n\n" + r"\begin{thebibliography}{99}" + "\n"
        content += "\n\n".join(entries) + "\n" + r"\end{thebibliography}"
    return top + marker + "\n\n" + content + "\n" + r"\end{document}" + "\n"
