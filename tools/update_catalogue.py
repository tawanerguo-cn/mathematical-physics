"""Build both manuscript catalogues and the English family pages.

Run from any directory with Python 3.10 or newer. The Chinese research notes
and the imported EEC source tree are maintained separately.
"""
from pathlib import Path
import json
import re

ROOT = Path(__file__).resolve().parents[1]
SITE = "https://github.com/tawanerguo-cn/mathematical-physics"
SLUGS = ("spin-chains", "electrons", "quantum-hall", "qcd")


def write(path, text):
    (ROOT / path).write_text(text.strip() + "\n", encoding="utf-8", newline="\n")


def load(name):
    return json.loads((ROOT / "preprints" / name).read_text(encoding="utf-8"))


def math(text):
    # Protect Markdown punctuation such as vertical bars inside inline math.
    return re.sub(r"\$([^$\n]+)\$", lambda m: "$`" + m[1] + "`$", text)


def sources(paper):
    pdf = paper.get("pdf", str(Path(paper["file"]).with_suffix(".pdf")).replace("\\", "/"))
    return (pdf, pdf[:-4] + ".tex", paper["file"])


def paper_link(paper, other, prefix, en):
    pdf, tex, original = sources(paper)
    translation = sources(other)[0]
    switch = "中文 PDF" if en else "English PDF"
    return (f"**[{math(paper['title'])}]({prefix}{pdf})**<br>\n"
            f"  [PDF]({prefix}{pdf}) · [TeX]({prefix}{tex}) · "
            f"[Markdown]({prefix}{original}) · [{switch}]({prefix}{translation})")


def make_index(current, alternate, en):
    groups = list(dict.fromkeys(f["group"] for f in current))
    if en:
        lines = [
            "# Mathematical physics manuscripts",
            "[Home](README.md) · [Overview (PDF)](overview.pdf) · [中文版](CONTENTS.zh-CN.md)",
            "**68 manuscripts in 22 families.** Each entry states the problem and the scope of "
            "the results. Family titles link to supporting material. Manuscript titles open the PDF.",
        ]
        table = ["| Research area | Families | Manuscripts |", "| :--- | :--- | ---: |"]
    else:
        lines = [
            "# 数学物理手稿目录",
            "[首页](README.zh-CN.md) · [总览 PDF](overview.zh-CN.pdf) · [English](CONTENTS.md)",
            "**22 个专题，68 份主文。** 每个专题先列研究问题、条件与结论，随后列出各篇主文和摘要。"
            "点击专题名查看补充材料，点击篇名阅读 PDF。",
        ]
        table = ["| 研究方向 | 专题 | 主文 |", "| :--- | :--- | ---: |"]
    for name, slug in zip(groups, SLUGS):
        group = [f for f in current if f["group"] == name]
        numbers = group[0]["id"]
        if len(group) > 1:
            numbers += "–" + group[-1]["id"]
        count = sum(len(f["papers"]) for f in group)
        table.append(f"| [{name}](#{slug}) | {numbers} | {count} |")
    lines.append("\n".join(table))
    for group, slug in zip(groups, SLUGS):
        lines.extend([f'<a name="{slug}"></a>', f"## {group}"])
        for family, alt in zip(current, alternate, strict=True):
            if family["group"] != group:
                continue
            key, folder = family["id"], family["path"] + "/"
            dest = folder if en else folder + "README.zh-CN.md"
            lines.extend([f'<a name="family-{key}"></a>',
                          f"### [{key}. {family['title']}]({dest})", math(family["summary"])])
            for j, (p, q) in enumerate(zip(family["papers"], alt["papers"], strict=True), 1):
                entry = f"- {key}.{j:02d}  " + paper_link(p, q, folder, en)
                lines.append(entry + "\n\n  " + math(p["abstract"]))
            lines.append("---")
    if en:
        lines.extend(["## Work in progress",
                      "The [draft on the zero-temperature entropy of paired states]"
                      "(drafts/Paired-state-entropy/README.en.md) lacks a sampling estimate "
                      "needed for the upper bound. It is excluded from the count above."])
    else:
        lines.extend(["## 未完成稿",
                      "[配对态的零温熵](drafts/Paired-state-entropy/)还缺少证明上界所需的取样估计，未计入上表。"])
    write("CONTENTS.md" if en else "CONTENTS.zh-CN.md", "\n\n".join(lines))


def family_page(family, other):
    code, folder = family["id"], family["path"]
    lines = ["# " + family["title"],
             f"[Mathematical Physics](../../README.md) · [Family {code}](../../CONTENTS.md#family-{code}) · "
             "[中文](README.zh-CN.md)", math(family["summary"]), "## Manuscripts"]
    for j, (paper, zh) in enumerate(zip(family["papers"], other["papers"], strict=True), 1):
        lines.append(f"- {code}.{j:02d}  " + paper_link(paper, zh, "", True) +
                     "\n\n  " + math(paper["abstract"]))
    if code == "022":
        lines.append((ROOT / folder / "REPRODUCE.md").read_text(encoding="utf-8").strip())
    else:
        lines.append("## Supporting material")
        lines.append("The [original research notes](README.zh-CN.md) explain how the proofs "
                     "and supporting arguments fit together. They include links to the literature "
                     "and specify which steps have been checked.")
        materials = []
        root = ROOT / folder
        for sub, title in (("复核", "Supplementary derivations"),
                           ("checks", "Computational checks and data"),
                           ("公开证书", "Seidel–Tang certificate and replay logs")):
            if (root / sub).is_dir():
                materials.append(f"[{title}]({sub}/)")
        if materials:
            lines.append(" · ".join(materials))
        if code == "010":
            lines.append("The planar certificate and the spherical gap proof are due to "
                         "Alexander Seidel and Xiang Tang. See the "
                         "[original archive](https://doi.org/10.5281/zenodo.25621111) "
                         "for the authors’ terms and the underlying proofs.")
    lines.extend(["## Compilation and citation",
                  "Each TeX file compiles independently. Run pdfLaTeX twice for English "
                  "or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for "
                  "the required packages. When citing a specific result, include its manuscript "
                  "number, title and Git revision.",
                  "```bibtex\n@misc{mathphys2026" + code + ",\n  title = {" + family["title"] +
                  "},\n  year = {2026},\n  howpublished = {Mathematical Physics, " + code +
                  "},\n  url = {" + SITE + "/tree/main/" + folder + "}\n}\n```"])
    write(folder + "/README.md", "\n\n".join(lines))


def main():
    en = load("catalogue.en.json")
    zh = load("catalogue.json")
    for family, original in zip(en, zh, strict=True):
        if family["id"] != original["id"] or family["path"] != original["path"]:
            raise ValueError(f"Mismatched family {family['id']}")
        family_page(family, original)
    make_index(en, zh, True)
    make_index(zh, en, False)


if __name__ == "__main__":
    main()
