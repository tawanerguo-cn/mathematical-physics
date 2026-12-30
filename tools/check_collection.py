"""Check the publication index, case-sensitive local links and source imports."""
import ast
from collections import Counter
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
    idx = read("CONTENTS.zh-CN.md")
    english = json.loads(read("preprints/catalogue.en.json"))
    other = read("CONTENTS.md")
    formulas, labels = 0, 0
    numbers = set()
    papers = set()
    for family, translated in zip(collection, english, strict=True):
        number = family["id"]
        require(number not in numbers, f"duplicate identifier {number}")
        numbers.add(number)
        require(f'name="family-{number}"' in idx, f"missing anchor {number}")
        require(family["path"] + "/README.md" in files, f"missing overview for {number}")
        require(number == translated["id"] and family["path"] == translated["path"],
                f"mismatched family {number}")
        require(f'name="family-{number}"' in other, f"missing English anchor {number}")
        require(family["path"] + "/README.zh-CN.md" in files, f"missing Chinese notes {number}")
        for item, en in zip(family["papers"], translated["papers"], strict=True):
            path = family["path"] + "/" + item["file"]
            require(path in files and f"({path})" in idx, f"unlisted manuscript {path}")
            require(path not in papers, f"duplicate manuscript {path}")
            papers.add(path)
            require(item["file"] == en["original"], f"mismatched translation {path}")
            prefix = family["path"] + "/"
            for paper, index in ((item, idx), (en, other)):
                pdf = prefix + paper.get("pdf", paper["file"][:-3] + ".pdf")
                for target in (prefix + paper["file"], pdf, pdf[:-4] + ".tex"):
                    require(target in files and f"({target})" in index, f"missing edition {target}")
            original, target = read(path), read(prefix + en["file"])
            if path.startswith(EEC):
                for old, new in ((r"\(", "$"), (r"\)", "$"), (r"\[", "$$"), (r"\]", "$$")):
                    original = original.replace(old, new)
            expr = re.compile(r"\$\$.*?\$\$|\$[^$\n]+\$", re.S)
            # Newlines within a displayed formula can be reflowed in translation.
            a, b = ([re.sub(r"\s+", " ", formula) for formula in expr.findall(text)]
                    for text in (original, target))
            require(len(a) == len(b), f"formula count differs {path}")
            # Inline variables may change order with English word order. Text
            # labels inside formulas are translated and checked separately.
            missing = Counter(a) - Counter(b)
            require(all(re.search(r"[\u3400-\u9fff]", m) for m in missing),
                    f"missing math expression {path}")
            displays = [[m for m in values if m.startswith("$$")] for values in (a, b)]
            for x, y in zip(*displays, strict=True):
                require(x == y or re.search(r"[\u3400-\u9fff]", x), f"display mismatch {path}")
            for pattern in (r"\\tag\{([^{}]+)\}", r"^#+(?= )", r"\]\((https?://[^)\n]+)\)"):
                require(re.findall(pattern, original, re.M) == re.findall(pattern, target, re.M),
                        f"translation structure differs {path}")
            formulas += len(a)
            labels += sum(missing.values())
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
    print(f"Compared {formulas} mathematical expressions per language, including {labels} translated labels.")
    print("EEC archive tree matches", TREE)


if __name__ == "__main__":
    main()
