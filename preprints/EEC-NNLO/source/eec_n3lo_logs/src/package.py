"""Build or verify the standalone EEC research bundle (stdlib only)."""

import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import re
from urllib.parse import unquote
import zipfile

ROOT = Path(__file__).resolve().parents[1]
FILELIST = "manifest.sha256"
DIST = "eec_n3lo_logs.zip"


def rel(p):
    return p.relative_to(ROOT).as_posix()


def sections():
    def key(p):
        m = re.fullmatch(r"(\d+)([a-z]*)_.+\.md", p.name)
        if not m:
            raise ValueError(p.name)
        return int(m[1]), m[2]

    for path in sorted((ROOT / "derivations").glob("*.md"), key=key):
        i, s = key(path)
        line = path.read_text(encoding="utf-8").splitlines()[0]
        if not line.startswith("# "):
            raise ValueError(f"missing title: {path}")
        title = re.sub(r"^#\s+(?:\d+[a-z]*[.、]?\s+)?", "", line)
        yield i, s, title, rel(path)


def index_text():
    names = [
        (1, "四阶全图证明"),
        (7, "味数结构与任意阶条件"),
        (10, "软树、共线区域和五阶固定图"),
        (18, "任意软树与嵌套圈的范围"),
        (22, "前向图、标记与固定角极点"),
        (25, "移动位置和有分子的示例"),
        (29, "五阶的完整分类与检验"),
        (34, "五阶留数与对数上界"),
        (39, "系数、临界位置与五阶端点"),
        (46, "六阶双软图、比较与外部赋值"),
        (51, "六阶的图族枚举与轮廓投影"),
        (60, "测量源、双标记与剩余圈图"),
        (64, "单标记与双标记的物理限制"),
        (71, "系数查询、图拓扑和更高阶判据"),
        (76, "六阶平面切口和反演条件"),
        (81, "角分支碰撞与重数"),
        (86, "颜色计数、泡插入与近端消去"),
        (91, "平面图的一般证明与味数骨架"),
        (96, "高味数的非平面检验与六阶十个位置"),
        (101, "降图、能量路径及近端修正"),
        (106, "分槽、双标记与共同位置"),
        (111, "硬反冲和斜率 8"),
        (116, "投影分子及斜率 9、10、11 的原图"),
        (122, "单远端与双远端的积分"),
        (127, "硬端点、普通权极阶与近端分离"),
        (132, "六阶总结果和频率分段"),
        (138, "普通权斜率 9 和宽角软图"),
        (143, "斜率 11 的最高留数与协变态求和"),
    ]
    start = [
        "# 推导索引",
        "",
        "[总览](README.md) · [复算说明](REPRODUCE.md) · [检验记录](results/verification.json)",
        "",
        "编号保留推导间的交叉引用。可按研究问题跳读。",
        "",
        "* 四阶完整颜色先读第 1 节。第 2–6b 节给出证明细节。",
        "* 五阶完整颜色先读第 38 节。直接证明的两个端点估计在第 43、45 节。",
        "* 任意阶最高味数从第 7 节进入。低次对数见第 40 节，常数见第 42 节，可执行接口在第 71 节。",
        "* 六阶直接读[第 132 节](derivations/132_sixth_result.md)。第 99 节给普通权的四个系数，第 116 节给改变能量权的条件。",
        "* 任意阶的领先颜色与高味数分别读[第 95 节](derivations/95_leading_all.md)和[第 100 节](derivations/100_third_flavour.md)。",
        "* 任意阶完整颜色仍待解决。第 9、24b、58.6、102、104 节列出充分条件、限制及反例。",
    ]
    labels = set()
    last = None
    for i, s, title, path in sections():
        cat = max(q for q in names if i >= q[0])
        if cat != last:
            last = cat
            start += ["", "## " + cat[1], ""]
        label = str(i) + s
        if label in labels:
            raise ValueError(f"duplicate section {label}")
        labels.add(label)
        start.append(f"* [{label}　{title}]({path})")
    return "\n".join(start) + "\n"


def files():
    wanted = {"README.md", "REPRODUCE.md", "INDEX.md", "requirements.txt"}
    for name, exts in [
        ("src", {".py", ".hpp", ".cpp"}),
        ("derivations", {".md"}),
        ("tests", {".py"}),
        ("results", {".gz", ".json", ".log"}),
        ("evidence", {".gz", ".json", ".zip", ".log", ".md", ".txt"}),
    ]:
        folder = ROOT / name
        paths = folder.rglob("*") if name == "evidence" else folder.glob("*")
        for p in paths:
            if p.is_file() and p.suffix in exts:
                if p.is_symlink() or p.resolve() != p.absolute():
                    raise ValueError(f"unexpected link {p}")
                wanted.add(rel(p))
    return {p: (ROOT / p).read_bytes() for p in sorted(wanted)}


def review(payload):
    from gzip import decompress

    dirs = {""}
    for name in payload:
        dirs.update(str(p).replace("\\", "/") for p in Path(name).parents)
    defects = []
    for name, raw in payload.items():
        if name.endswith((".py", ".md", ".cpp", ".hpp", ".txt", ".log")):
            text = raw.decode("utf-8")
            if "\ufffd" in text or "\x00" in text:
                defects.append((name, "invalid text"))
        if name.endswith(".py"):
            ast.parse(text, filename=name)
        if name.endswith((".json", ".json.gz")):
            json.loads(decompress(raw) if name.endswith(".gz") else raw)
        if name.endswith(".md"):
            for no, line in enumerate(text.splitlines(), 1):
                for m in re.finditer(r"\[[^]\n]*\]\(([^)\n]+)\)", line):
                    ref = m[1].split("#")[0]
                    if not ref or ref.startswith(("http://", "https://")):
                        continue
                    if not ("/" in ref or re.search(r"\.[a-zA-Z0-9]{1,5}$", ref) or ref in dirs):
                        continue
                    item = unquote(ref)
                    p = (ROOT / name).parent.joinpath(item).resolve()
                    if not p.is_relative_to(ROOT) or rel(p) not in payload and rel(p) not in dirs:
                        defects.append((name, no, ref))
    if defects:
        raise ValueError(f"broken references or text: {defects}")
    if payload["INDEX.md"] != index_text().encode():
        raise ValueError("section index is stale")


def manifest(payload):
    return "".join(f"{hashlib.sha256(v).hexdigest()}  {k}\n" for k, v in payload.items()).encode(
        "utf-8"
    )


def check():
    payload = files()
    expected = (ROOT / FILELIST).read_bytes()
    if expected != manifest(payload):
        registered = {v[66:]: v[:64] for v in expected.decode().splitlines()}
        actual = {k: hashlib.sha256(v).hexdigest() for k, v in payload.items()}
        diff = sorted(k for k in set(registered) | set(actual) if registered.get(k) != actual.get(k))
        raise ValueError(f"manifest differs: {diff}")
    review(payload)
    print("Verified", len(payload), "files including internal documentation links.")
    return payload


def build():
    (ROOT / "INDEX.md").write_text(index_text(), encoding="utf-8", newline="\n")
    data = files()
    review(data)
    body = manifest(data)
    (ROOT / FILELIST).write_bytes(body)
    payload = {**data, FILELIST: body}
    target = ROOT / DIST
    tmp = target.with_suffix(f".{os.getpid()}.partial")
    with zipfile.ZipFile(tmp, "w") as z:
        for k, v in payload.items():
            info = zipfile.ZipInfo("eec_n3lo_logs/" + k)
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            comp = zipfile.ZIP_STORED if k.endswith((".gz", ".zip")) else zipfile.ZIP_DEFLATED
            z.writestr(info, v, compress_type=comp, compresslevel=9)
    with zipfile.ZipFile(tmp) as z:
        if z.testzip() is not None or len(z.namelist()) != len(payload):
            raise ValueError(tmp)
        for k, v in payload.items():
            if z.read("eec_n3lo_logs/" + k) != v:
                raise ValueError(k)
    tmp.replace(target)
    print(
        len(payload),
        "files",
        target.stat().st_size,
        "bytes",
        hashlib.sha256(target.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["check", "build", "index", "lint"])
    action = p.parse_args().action
    if action == "check":
        check()
    elif action == "index":
        (ROOT / "INDEX.md").write_text(index_text(), encoding="utf-8", newline="\n")
    elif action == "lint":
        review(files())
    else:
        build()
