#!/usr/bin/env python3
"""Build standalone REVTeX sources and PDFs from the repository catalogues.

Run in the repository root with Python 3.10+, Pandoc 3 and TeX Live or MiKTeX.
    python tools/build_papers.py --language all --jobs 4
    python tools/build_papers.py --language en --paper 001-01 --paper 022-03
    python tools/build_papers.py --language en --topic 007 --only-existing
Use --output DIR to stage under DIR/preprints instead of beside the sources.
English uses pdfLaTeX. Chinese uses XeLaTeX, xeCJK and Fandol. Both need
REVTeX 4.2, Latin Modern, AMS, mathrsfs, esint, array, enumitem, graphicx,
needspace and hyperref. Only build trusted manuscripts.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path
import posixpath
import re
import shutil
import subprocess
import sys
import tempfile
from urllib.parse import quote, urlsplit
from paper_references import finalize_tex

BLOB = "https://github.com/tawanerguo-cn/mathematical-physics/blob/main/"
PREAMBLE = r"""% !TeX program = @ENGINE@
% This file is self-contained. Compile twice for PDF bookmarks.
\documentclass[aps,@JOURNAL@,preprint,tightenlines,notitlepage,amsmath,amssymb,nofootinbib]{revtex4-2}
@FONTS@
\usepackage{mathrsfs,graphicx,array,enumitem,needspace}
\usepackage[unicode,hidelinks,bookmarksopen=true]{hyperref}
\hypersetup{pdftitle={@TITLE@}}
\setlength\emergencystretch{3em}
\setlist{leftmargin=1.85em,topsep=.15em,itemsep=.15em,parsep=.16em}
\clubpenalty=5000 \widowpenalty=5000 \displaywidowpenalty=5000
\raggedbottom
\makeatletter
\AtBeginDocument{\def\frontmatter@abstractwidth{.91\textwidth}}
% Use the article spacing before the native abstract. The preprint
% branch otherwise inserts a forced break opportunity after the title.
\let\paperabstractblock\frontmatter@abstract@produce
\def\frontmatter@abstract@produce{%
 \begingroup\let\preprintsty@sw\@secondoftwo\paperabstractblock\endgroup}
\makeatother
% Use esint's mean integral without changing the other integral signs.
\DeclareSymbolFont{meanintegrals}{U}{esint}{m}{n}
\DeclareMathSymbol{\meanintegral}{\mathop}{meanintegrals}{'037}
\newcommand{\fint}{\meanintegral\nolimits}
\newsavebox{\paperbox}
\newdimen\paperwidthlimit
% Constrain only multiline titles, leaving REVTeX's font and spacing intact.
\newcommand{\balancedtitle}[1]{%
 \sbox{\paperbox}{#1}%
 \ifdim\wd\paperbox>\linewidth
  \paperwidthlimit=.56\wd\paperbox
  \ifdim\wd\paperbox>1.90\linewidth\paperwidthlimit=.385\wd\paperbox\fi
  \ifdim\paperwidthlimit>\linewidth\paperwidthlimit=\linewidth\fi
  \parbox{\paperwidthlimit}{\centering\hyphenpenalty=10000\exhyphenpenalty=10000 #1\par}%
 \else #1\fi}
\newcommand{\fitpaperbox}{%
 \ifdim\wd\paperbox>\paperwidthlimit
   \typeout{PAPERFIT line=\the\inputlineno\space width=\the\wd\paperbox\space limit=\the\paperwidthlimit}%
   \resizebox{\paperwidthlimit}{!}{\usebox{\paperbox}}%
 \else\usebox{\paperbox}\fi}
\newcommand{\paperequation}[2]{%
 \[\sbox{\paperbox}{$\displaystyle #2$}%
 \paperwidthlimit=\linewidth
 \if\relax\detokenize{#1}\relax\else\advance\paperwidthlimit by -4.5em\fi
 \hbox to \linewidth{\hss\fitpaperbox\hss
 \if\relax\detokenize{#1}\relax\else\llap{\normalfont(#1)}\fi}\]}
\newcommand{\papertable}[1]{%
 \par\smallskip\begingroup\small\setlength{\tabcolsep}{4pt}\renewcommand{\arraystretch}{1.18}%
 \sbox{\paperbox}{#1}\paperwidthlimit=\linewidth
 \noindent\makebox[\linewidth][c]{\fitpaperbox}\par\endgroup\smallskip}
\begin{document}
\pagestyle{plain}
"""

ZH_FONT = r"""\usepackage{xeCJK}
\setCJKmainfont[BoldFont=FandolSong-Bold.otf]{FandolSong-Regular.otf}
\setCJKmonofont{FandolFang-Regular.otf}
\renewcommand{\abstractname}{摘要}
\linespread{1.16}"""

EN_FONT = r"""\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\frenchspacing"""


def escape(text):
    special = {"\\": r"\textbackslash{}", "~": r"\textasciitilde{}",
               "^": r"\textasciicircum{}", "′": r"\ensuremath{\prime}",
               "\u3000": r"\quad{}", "−": r"\ensuremath{-}",
               "³": r"\textsuperscript{3}", "⁴": r"\textsuperscript{4}",
               "⁵": r"\textsuperscript{5}", "∎": r"\ensuremath{\blacksquare}",
               "≤": r"\ensuremath{\le}", "≥": r"\ensuremath{\ge}", "→": r"\ensuremath{\to}",
               "≈": r"\ensuremath{\approx}", "×": r"\ensuremath{\times}",
               " ": r"\,", "‑": r"\mbox{-}", " ": "~"}
    special.update({c: "\\" + c for c in "&%$#_{}"})
    return text.translate(str.maketrans(special))


def href(filepath, target):
    url = urlsplit(target)
    if url.scheme:
        if url.scheme not in {"https", "http"}:
            raise ValueError(f"Unsupported link: {target}")
        dest = target
    else:
        path = posixpath.normpath(posixpath.join(filepath.parent.as_posix(), url.path))
        if path.startswith(("../", "/")):
            raise ValueError(f"Link outside repository: {target}")
        dest = BLOB + quote(path, safe="/%-._~")
        if url.fragment:
            dest += "#" + quote(url.fragment, safe="%-._~")
    return "".join("\\" + c if c in "%#&" else c for c in dest)


def equation(math):
    tags = re.findall(r"\\tag\{([^{}]*)\}", math)
    if len(tags) > 1:
        raise ValueError("Only one tag per display is supported")
    body = re.sub(r"\\tag\{[^{}]*\}", "", math).strip()
    body = body.replace(r"\begin{split}", r"\begin{aligned}").replace(
        r"\end{split}", r"\end{aligned}")
    # Keep the four stereographic-coordinate definitions legible at full size.
    split = r"x_R(z)=R X_0(z/\sqrt T),\quad"
    if body.startswith(r"X_0(z)=") and split in body:
        body = (r"\begin{gathered}" + body.replace(split, split[:-5] + r"\\", 1)
                + r"\end{gathered}")
    tag = escape(tags[0]) if tags else ""
    return "\n" + r"\paperequation{" + tag + "}{" + body + "}\n"


def plain_title(nodes):
    parts = []
    for node in nodes:
        kind, value = node["t"], node.get("c")
        if kind == "Str":
            parts.append(value)
        elif kind == "Math":
            parts.append(value[1].replace(r"\ge", "≥"))
        elif kind in ("Space", "SoftBreak"):
            parts.append(" ")
        elif kind in ("Strong", "Emph"):
            parts.append(plain_title(value))
        elif kind == "Code":
            parts.append(value[1])
        elif kind == "Link":
            parts.append(plain_title(value[1]))
        else:
            raise ValueError(f"Unexpected heading content: {node}")
    return "".join(parts).replace("\u3000", " ")


@dataclass
class Paper:
    topic: str
    path: Path
    pdf: Path
    language: str
    key: str
    abstract: str

    def inline(self, nodes):
        result = []
        for node in nodes:
            kind, value = node["t"], node.get("c")
            if kind == "Str":
                result.append(escape(value))
            elif kind == "Space":
                result.append(" ")
            elif kind == "SoftBreak":
                result.append("\n")
            elif kind == "Math":
                math = value[1].strip()
                self.maths.append(math)
                # A math Roman alphabet has no Han glyphs. Keep these labels in text.
                math = re.sub(r"\\mathrm\{([\u3400-\u9fff]+)\}", r"\\text{\1}", math)
                math = re.sub(r"\{\\rm\s+([\u3400-\u9fff]+)\}", r"\\text{\1}", math)
                if value[0]["t"] == "DisplayMath":
                    result.append(equation(math))
                else:
                    if math == r"\pm2\pi e_1/L,\pm2\pi e_2/L":
                        math = math.replace(",", r",\allowbreak ")
                    if math.count("),(") >= 2:
                        math = math.replace("),(", r"),\allowbreak(")
                    if len(math) > 40 and math.count(",") >= 5 and not set(math) & set(r"{}[]()\\"):
                        math = math.replace(",", r",\allowbreak ")
                    result.append("$" + math + "$")
            elif kind in ("Strong", "Emph"):
                result.append((r"\textbf{" if kind == "Strong" else r"\emph{") +
                              self.inline(value) + "}")
            elif kind == "LineBreak":
                result.append(r"\newline{}")
            elif kind == "Code":
                code = escape(value[1]).replace("/", r"/\allowbreak{}")
                code = code.replace(r"\_", r"\_\allowbreak{}").replace(".", r".\allowbreak{}")
                result.append(r"{\small\ttfamily " + code + "}")
            elif kind == "Link":
                target = value[2][0]
                link = r"\href{" + href(self.path, target) + "}{" + self.inline(value[1]) + "}"
                result.append(link)
            else:
                raise ValueError(f"Unsupported inline: {node}")
        return "".join(result).strip()

    def table(self, table):
        _, caption, columns, head, bodies, foot = table
        if caption[1] or foot[1] or any(b[2] for b in bodies):
            raise ValueError("Unexpected caption, footer or intermediate header")
        formats = ["r" if c[0]["t"] == "AlignRight" else "l" for c in columns]
        # Paragraph columns allow long descriptions and math to share a page.
        mixed = {
            ("001", 3): [0.224, 0.335, 0.38],
            ("019", 4): [0.203, 0.276, 0.237, 0.214],
            ("020", 6): [0.177, 0.125, 0.261, 0.134, 0.098, 0.104],
            ("021", 3): [0.228, 0.396, 0.323],
            ("022", 3): [0.379, 0.235, 0.333],
        }.get((self.topic, len(columns)))
        if self.language == "en":
            if self.topic == "004" and len(columns) == 4:
                mixed = [0.201, 0.173, 0.295, 0.257]
            if self.topic == "014" and len(columns) == 5 and self.key == "014-01":
                mixed = [0.141, 0.291, 0.138, 0.142, 0.213]
        if mixed:
            formats = [r">{\raggedright\arraybackslash}p{" + str(w) + r"\linewidth}" for w in mixed]
        lines = [r"\papertable{\begin{tabular}{@{}" + "".join(formats) + r"@{}}"]
        for section, rows in enumerate([head[1], [r for b in bodies for r in b[3]]]):
            for _, cells in rows:
                content = []
                for _, _, rowspan, colspan, blocks in cells:
                    if (rowspan, colspan) != (1, 1):
                        raise ValueError("Merged table cells are not supported")
                    cell = self.blocks(blocks).strip()
                    content.append(cell if section else r"\textbf{" + cell + "}")
                lines.append(" & ".join(content) + r" \\")
            if not section:
                lines.append(r"\noalign{\vskip .25em}")
        return "\n".join(lines) + "\n" + r"\end{tabular}}"

    def blocks(self, nodes):
        result = []
        for node in nodes:
            kind, value = node["t"], node.get("c")
            if kind in ("Plain", "Para"):
                result.append(self.inline(value))
            elif kind == "Header":
                level, _, words = value
                label = escape(plain_title(words))
                text = self.inline(words)
                if level not in (2, 3, 4):
                    raise ValueError(f"Unsupported heading level: {level}")
                if level == 3 and not self.has_sections:
                    level = 2
                command = {2: "section", 3: "subsection", 4: "subsubsection"}[level]
                result.append(r"\Needspace{4\baselineskip}" + "\n" +
                              "\\" + command + r"*{\texorpdfstring{" + text + "}{" + label + "}}")
            elif kind in ("OrderedList", "BulletList"):
                if kind == "OrderedList":
                    attrs, items = value
                    name = "enumerate"
                    options = f"[start={attrs[0]}]"
                else:
                    items = value
                    name, options = "itemize", ""
                result.append(r"\begin{" + name + "}" + options + "\n" +
                              "\n".join(r"\item " + self.blocks(item) for item in items) +
                              "\n" + r"\end{" + name + "}")
            elif kind == "Table":
                result.append(self.table(value))
            else:
                raise ValueError(f"Unsupported block: {kind}")
        return "\n\n".join(result)

    @property
    def engine(self):
        return "pdflatex" if self.language == "en" else "xelatex"

    @property
    def log_name(self):
        return f"{self.language}-{self.key}"

    def front_matter_spacing(self):
        # A small adjustment to display spacing keeps the final references
        # together in these manuscripts. Body type and margins stay unchanged.
        compact = {
            "en-006-04", "en-007-09", "en-007-14", "en-019-01",
            "zh-007-13", "zh-008-02", "zh-009-07", "zh-017-01", "zh-018-01",
        }
        if self.log_name not in compact:
            return ""
        leading = {"en-006-04": "0.985", "en-019-01": "0.975", "zh-009-07": "1.13"}
        spacing = (r"\linespread{" + leading[self.log_name] + r"}\selectfont" + "\n"
                   if self.log_name in leading else "")
        return (spacing + r"\addtolength{\abovedisplayskip}{-1.5pt}" + "\n" +
                r"\addtolength{\belowdisplayskip}{-1.5pt}" + "\n" +
                r"\addtolength{\belowdisplayshortskip}{-1pt}" + "\n\n")

    def render(self, text):
        if "$" not in text:
            text = re.sub(r"\\\((.*?)\\\)", lambda m: "$" + m[1] + "$", text)
            text = re.sub(r"(?<!\\)\\\[([\s\S]*?)\\\]", lambda m: "$$" + m[1] + "$$", text)
        blocks = markdown(text)
        if not blocks or blocks[0]["t"] != "Header" or blocks[0]["c"][0] != 1:
            raise ValueError("Expected a top-level title at the start")
        abstract = markdown(self.abstract)
        if not abstract or any(b["t"] != "Para" for b in abstract):
            raise ValueError("The catalogue abstract must contain one or more paragraphs")
        self.maths = []
        self.has_sections = any(n["t"] == "Header" and n["c"][0] == 2 for n in blocks)
        title_nodes = blocks[0]["c"][2]
        title = escape(plain_title(title_nodes))
        body_title = self.inline(title_nodes)
        summary = self.blocks(abstract)
        body = self.blocks(blocks[1:])
        contents = text.split("\n", 1)
        all_text = "\n\n".join((contents[0], self.abstract, contents[1]))
        expected = [display.strip() or inline.strip() for display, inline
                    in re.findall(r"\$\$([\s\S]*?)\$\$|\$([^\n$]+)\$", all_text)]
        if [" ".join(m.split()) for m in expected] != [" ".join(m.split()) for m in self.maths]:
            raise ValueError("Pandoc changed or omitted a math expression")
        header = (PREAMBLE.replace("@ENGINE@", self.engine)
                  .replace("@JOURNAL@", "prd" if self.topic == "022" else "prb")
                  .replace("@FONTS@", EN_FONT if self.language == "en" else ZH_FONT)
                  .replace("@TITLE@", title))
        url = href(self.path, self.path.name)
        front = (r"\title{\texorpdfstring{\balancedtitle{\href{" + url + "}{" + body_title + "}}}{" + title + "}}\n"
                 + r"\begin{abstract}" + "\n" + summary + "\n" + r"\end{abstract}" + "\n"
                 + r"\maketitle" + "\n" + r"\thispagestyle{plain}" + "\n\n"
                 + self.front_matter_spacing())
        # A blank paragraph before a standalone display adds an unwanted line.
        body = re.sub(r"(?<=\S)\n\n(?=\\paperequation)", "\n", body)
        if self.language == "en":
            body = re.sub(r"(\\paperequation[^\n]*(?:\n[^\n]+)*\n\n)(?=[a-z])",
                          r"\1\\noindent ", body)
        return finalize_tex(self, header + front + body + "\n" + r"\end{document}" + "\n")


def markdown(text):
    reader = "markdown+tex_math_dollars-raw_tex-raw_html-smart-fancy_lists"
    proc = subprocess.run(["pandoc", "-f", reader, "-t", "json"], input=text.encode(),
                          capture_output=True, check=True)
    return json.loads(proc.stdout)["blocks"]


def build(paper, options, engines):
    source = options.root / paper.path
    tex = paper.render(source.read_text(encoding="utf-8-sig"))
    # TeX treats backslash-space as a control sequence. Preserve that space
    # before a line ending, and make regular and source-only builds identical.
    tex = "\n".join((line + "%" if line.endswith("\\ ") else line.rstrip())
                    for line in tex.splitlines()) + "\n"
    dest = options.output / paper.pdf
    dest.parent.mkdir(parents=True, exist_ok=True)
    if options.tex_only:
        dest.with_suffix(".tex").write_text(tex, encoding="utf-8", newline="\n")
        return f"TeX {paper.log_name}: {paper.path}"
    xetex = engines[paper.engine]
    # ASCII-only job names keep TeX's auxiliary-file handling portable.
    with tempfile.TemporaryDirectory(dir=options.work) as tmp:
        job = Path(tmp)
        (job / "paper.tex").write_text(tex, encoding="utf-8", newline="\n")
        for i in range(2):
            proc = subprocess.run(xetex, cwd=job, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, timeout=180)
            log = (job / "paper.log").read_text(encoding="utf-8", errors="replace") \
                if (job / "paper.log").exists() else ""
            if options.work:
                logs = options.work / paper.log_name
                logs.mkdir(parents=True, exist_ok=True)
                (logs / "paper.tex").write_text(tex, encoding="utf-8")
                (logs / "paper.log").write_text(log, encoding="utf-8")
            if proc.returncode:
                raise RuntimeError(proc.stdout.decode("utf-8", "replace")[-1300:])
        warnings = re.findall(r"^(?:Missing character:|Overfull |PAPERFIT ).*$", log, re.M)
        if any(w.startswith(("Missing character", "Overfull")) for w in warnings):
            raise ValueError("\n".join(warnings[:12]))
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(job / "paper.pdf", dest)
        shutil.copyfile(job / "paper.tex", dest.with_suffix(".tex"))
        return f"{paper.path} ({len(paper.maths)} math expressions)" + "".join("\n  " + w for w in warnings)


def add_selection(parser):
    parser.add_argument("--language", choices=["zh", "en", "all"], default="zh")
    parser.add_argument("--topic", action="append", help="Three-digit topic, repeatable")
    parser.add_argument("--paper", action="append", help="ID such as 001-01 or Markdown filename, repeatable")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Repository root")
    parser.add_argument("--output", type=Path, help="Output tree, defaults to repository root")
    parser.add_argument("--work", type=Path, help="Keep TeX and logs in this folder")
    parser.add_argument("--only-existing", action="store_true", help="Skip manuscripts not yet available")


def selected_papers(args):
    args.root = args.root.resolve()
    args.output = (args.output or args.root).resolve()
    if args.work:
        args.work = args.work.resolve()
        args.work.mkdir(parents=True, exist_ok=True)
    papers, destinations = [], set()
    missing = set(args.paper or [])
    languages = ("zh", "en") if args.language == "all" else (args.language,)
    for language in languages:
        name = "catalogue.en.json" if language == "en" else "catalogue.json"
        catalogue = json.loads((args.root / "preprints" / name).read_text(encoding="utf-8-sig"))
        for topic in catalogue:
            code = topic["id"]
            if args.topic and code not in args.topic:
                continue
            for ix, item in enumerate(topic["papers"], 1):
                stem = Path(item["file"]).stem
                number = int(stem) if language == "en" and stem.isdigit() else ix
                key = f"{code}-{number:02d}"
                selectors = {key, item["file"]}
                if args.paper and selectors.isdisjoint(args.paper):
                    continue
                missing.difference_update(selectors)
                path = Path(topic["path"]) / item["file"]
                if path.is_absolute() or ".." in path.parts or path.suffix != ".md":
                    raise ValueError(f"Invalid manuscript path: {path}")
                if args.only_existing and not (args.root / path).is_file():
                    print(f"Skipped missing {language}-{key}: {path}", file=sys.stderr)
                    continue
                pdf = Path(item.get("pdf", str(Path(item["file"]).with_suffix(".pdf"))))
                if not pdf.parts or pdf.parts[0] != "preprints":
                    pdf = Path(topic["path"]) / pdf
                if pdf.is_absolute() or ".." in pdf.parts or pdf.suffix != ".pdf" or pdf in destinations:
                    raise ValueError(f"Invalid or duplicate PDF path: {pdf}")
                destinations.add(pdf)
                papers.append(Paper(code, path, pdf, language, key, item["abstract"]))
    if missing:
        raise ValueError("Unknown paper(s): " + ", ".join(sorted(missing)))
    if not papers:
        raise ValueError("No matching manuscripts")
    return papers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_selection(parser)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--tex-only", action="store_true", help="Write standalone sources without compiling")
    args = parser.parse_args()
    papers = selected_papers(args)
    engines = {}
    if not args.tex_only:
        for engine in {p.engine for p in papers}:
            cmd = [engine, "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode"]
            if b"MiKTeX" in subprocess.check_output([engine, "--version"]):
                cmd.append("--disable-installer")
            engines[engine] = cmd + ["paper.tex"]
    failures = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [(paper, pool.submit(build, paper, args, engines)) for paper in papers]
        for paper, task in tasks:
            try:
                print(task.result(), flush=True)
            except Exception as error:
                failures.append(paper.path)
                print(f"ERROR {paper.log_name} {paper.path}: {error}", file=sys.stderr, flush=True)
    print(f"Built {len(papers)-len(failures)} of {len(papers)} papers.")
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
