"""Check the publication index, case-sensitive local links and source imports."""
import ast
import json
import posixpath
import re
import subprocess
from pathlib import Path
from urllib.parse import unquote, urlsplit

from update_catalogue import MERGED, documents, refresh

ROOT = Path(__file__).resolve().parents[1]
EEC = "preprints/EEC-NNLO/source/"
TREE = "79aabaa6f1fb997b30e55af9910b305d98aa92c3"
SOURCE_COMMIT = "c78d590bbea529acb19878022f325fb7df381eff"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode("utf-8").strip()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return (ROOT / path).read_text(encoding="utf-8-sig")


def links(text):
    text = re.sub(r"^\x60\x60\x60.*?^\x60\x60\x60[ \t]*$", "", text, flags=re.M | re.S)
    text = re.sub(r"\$\$.*?\$\$|\$[^\n$]+\$", "", text, flags=re.S)
    for found in re.finditer(r"\[[^\n\[\]]*\]\(([^)\n]+)\)", text):
        loc = urlsplit(found[1])
        if not loc.scheme and (loc.path or loc.fragment):
            yield unquote(loc.path), unquote(loc.fragment)


def displays(text):
    return [" ".join(block.split()) for block in re.findall(r"\$\$(.*?)\$\$", text, re.S)]


def check_documents(files):
    catalog = refresh()
    require(len({p["id"] for p in catalog}) == len(catalog), "duplicate paper number")
    for path, expected in documents(catalog):
        require(path in files and read(path) == expected.strip() + "\n", f"stale file {path}")
    defined = {p["path"] for p in catalog}
    require(defined == {str(Path(p).parent.as_posix()) for p in files
                        if p.startswith("preprints/") and p.endswith("/paper.md") and not p.startswith(EEC)},
            "unexpected paper directory")
    previous = []
    formulas, labels, tag_count = 0, 0, 0
    for p in catalog:
        previous.extend(p["sources"])
        require([x for x in p["section_sources"] if x in p["sources"]] == p["sources"], p["id"])
        for source in set(p["section_sources"]) - set(p["sources"]):
            require(source in files, f"missing supplementary source {source}")
        texts = []
        for lang, ext in (("en", ""), ("zh", ".zh-CN")):
            entry = p[lang]
            index = read("CONTENTS" + ext + ".md")
            for field in ("file", "tex", "pdf"):
                file = p["path"] + "/" + entry[field]
                require(file in files and f"({file})" in index, f"missing {file}")
            md = read(p["path"] + "/" + entry["file"])
            require(re.findall(r'^<a name="sec-(\d+)"></a>$', md, re.M) ==
                    [str(n) for n in range(1, 3 + len(entry["sections"]))], f"sections {file}")
            headings = re.findall(r"^#{2,4} ([0-9.]+)[ 　]", md, re.M)
            require(len(headings) == len(set(headings)), f"duplicate heading {file}")
            tags = re.findall(r"\\tag\{([^{}]+)\}", md)
            require(len(set(tags)) == len(tags), f"duplicate equation in {file}")
            tex = read(p["path"] + "/" + entry["tex"])
            require(r"\begin{thebibliography}" in tex, f"missing references in {file}")
            require(tags == re.findall(r"\\paperequation\{([^{}]+)\}", tex), f"TeX tags {file}")
            texts.append(md)
        en, zh = texts
        for pattern in (r"\\tag\{([^{}]+)\}", r"\]\((https?://[^)\n]+)\)"):
            require(re.findall(pattern, en) == re.findall(pattern, zh), "translation mismatch " + p["id"])
        tag_count += len(tags)
        # A small number of displayed equations have translated text labels.
        # Inline formulas can move when a sentence is translated.
        for a, b in zip(displays(en), displays(zh), strict=True):
            formulas += 1
            if a != b:
                require(re.search(r"[\u3400-\u9fff]", b), "display mismatch " + p["id"])
                labels += 1
    require(len(previous) == len(set(previous)) == 68, "expected 68 distinct first-edition entries")
    active = {p["id"] for p in catalog}
    require(active.isdisjoint(MERGED) and active | set(MERGED) == {f"{n:02d}" for n in range(1, 18)},
            "incomplete second-edition concordance")
    for ext in ("", ".zh-CN"):
        index = read("CONTENTS" + ext + ".md")
        for old, (current, start, end, _) in MERGED.items():
            paper = next(p for p in catalog if p["id"] == current)
            require(f'name="paper-{old}"' in index and 2 <= start <= end <= 1 + len(paper["en"]["sections"]),
                    f"invalid merged section range for {old}")
    print(f"Checked {len(catalog)} papers in two languages and {len(previous)} earlier entries.")
    print(f"Compared {formulas} display pairs including {labels} with translated labels and {tag_count} tags.")


def check_links(files):
    folders = {str(p).replace("\\", "/") for name in files for p in Path(name).parents}
    cache = {}
    problems = []
    counted = 0
    for name in sorted(files):
        if name.startswith(EEC):
            continue
        if name.endswith(".py"):
            ast.parse(read(name), filename=name)
        if name.endswith(".md"):
            for url, anchor in links(read(name)):
                dest = posixpath.normpath(posixpath.join(posixpath.dirname(name), url)) if url else name
                counted += 1
                if dest not in files and dest not in folders:
                    problems.append(f"{name} -> {url}")
                elif anchor and dest in files and dest.endswith(".md") and not dest.startswith(EEC):
                    if dest not in cache:
                        cache[dest] = read(dest)
                    if (anchor.startswith(("sec-", "paper-")) or dest.startswith("CONTENTS")) and \
                            f'name="{anchor}"' not in cache[dest]:
                        problems.append(f"{name} -> {url}#{anchor}")
    require(not problems, "\n".join(problems))
    print(f"Checked {counted} relative links and all paper and section anchors.")


def main():
    files = set(git("ls-files", "-z").strip("\0").split("\0"))
    require(len(files) == len({s.casefold() for s in files}), "case-insensitive path collision")
    check_documents(files)
    check_links(files)
    require(git("rev-parse", "HEAD:" + EEC[:-1]) == TREE, "EEC snapshot differs from source")
    if git("rev-parse", "--is-shallow-repository") == "false":
        git("merge-base", "--is-ancestor", SOURCE_COMMIT, "HEAD")
    print("EEC archive tree matches", TREE)


if __name__ == "__main__":
    main()
