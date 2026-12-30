"""Check the publication index, case-sensitive local links and source imports."""
import ast
import json
import posixpath
import re
import subprocess
from pathlib import Path
from urllib.parse import unquote, urlsplit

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
        if not loc.scheme and loc.path:
            yield unquote(loc.path)


def main():
    files = set(git("ls-files", "-z").strip("\0").split("\0"))
    folders = {str(p).replace("\\", "/") for name in files for p in Path(name).parents}
    require(len(files) == len({s.casefold() for s in files}), "case-insensitive path collision")
    collection = json.loads(read("preprints/catalogue.json"))
    idx = read("CONTENTS.md")
    numbers = set()
    papers = set()
    for family in collection:
        number = family["id"]
        require(number not in numbers, f"duplicate identifier {number}")
        numbers.add(number)
        require(f'name="family-{number}"' in idx, f"missing anchor {number}")
        require(family["path"] + "/README.md" in files, f"missing overview for {number}")
        for item in family["papers"]:
            path = family["path"] + "/" + item["file"]
            require(path in files and f"({path})" in idx, f"unlisted manuscript {path}")
            require(path not in papers, f"duplicate manuscript {path}")
            papers.add(path)
    counted = 0
    problems = []
    for name in sorted(files):
        if name.startswith(EEC):
            continue
        if name.endswith(".py"):
            ast.parse(read(name), filename=name)
        if name.endswith(".md"):
            for url in links(read(name)):
                dest = posixpath.normpath(posixpath.join(posixpath.dirname(name), url))
                counted += 1
                if dest not in files and dest not in folders:
                    problems.append(f"{name} -> {url}")
    require(not problems, "\n".join(problems))
    # A shallow clone may lack the parents of the imported EEC snapshot.
    require(git("rev-parse", "HEAD:" + EEC[:-1]) == TREE, "EEC snapshot differs from source")
    if git("rev-parse", "--is-shallow-repository") == "false":
        git("merge-base", "--is-ancestor", SOURCE_COMMIT, "HEAD")
    print(f"Checked {len(numbers)} families, {len(papers)} manuscripts and {counted} local links.")
    print("EEC archive tree matches", TREE)


if __name__ == "__main__":
    main()
