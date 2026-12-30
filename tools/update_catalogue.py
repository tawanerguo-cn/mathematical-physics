#!/usr/bin/env python3
"""Derive the bilingual catalogues and REVTeX overviews from the paper sources."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
BASE = 'https://github.com/tawanerguo-cn/mathematical-physics'
ARCHIVE = BASE + '/tree/manuscripts-2026-12-30'
V2 = BASE + '/releases/tag/papers-v2'
EDITION = 'papers-v3'
DOWNLOAD = BASE + '/releases/tag/' + EDITION
# Retired second-edition identifiers are stable aliases for the new sections.
MERGED = {
    '02': ('01', 9, 11, '02-Color-rotations-and-entanglement'),
    '06': ('05', 7, 13, '06-Weak-field-textures'),
    '10': ('08', 6, 7, '10-Single-electron-spectrum'),
}
TESTS = {
    '04': ('Quantum-Hall-ferromagnets', 'resolvent.py', 'Resolvent identities', '预解式恒等式'),
    '07': ('Nearly-flat-band-ferromagnetism', 'complex_projection.py', 'Complex hopping on a two-band torus', '双带环面上的复跃迁'),
    '08': ('Lieb-lattice-superconductivity', 'ward.py', 'Mixed response and the Ward identity', '混合响应和 Ward 恒等式'),
    '15': ('Quantum-Hall-area-laws', 'graded_counts.py', 'Graded dimensions from collision constraints', '由碰撞条件复算分次维数'),
}
EEC = BASE + '/releases/tag/eec-v20'
CAT = 'preprints/catalogue.json'
GROUPS = {
    '01': ('spin-chains', 'Spin chains', '自旋链'),
    '03': ('projected-bands', 'Projected flat bands', '投影平带'),
    '04': ('ferromagnets', 'Quantum Hall and Hubbard ferromagnets', '量子霍尔铁磁体与 Hubbard 铁磁体'),
    '08': ('lieb', 'Superconductivity on the Lieb lattice', 'Lieb 格子上的超导性'),
    '11': ('quantum-hall', 'Fractional quantum Hall systems', '分数量子霍尔系统'),
    '17': ('qcd', 'Working paper in perturbative QCD', '微扰量子色动力学工作稿'),
}
LABELS = {
    'Fredkin-chain': ('Deformed Fredkin chain', '形变 Fredkin 链'),
    'Motzkin-chain': ('Deformed Motzkin chain', '形变 Motzkin 链'),
    'Critical-path-chains': ('Critical region and periodic chains', '临界区和周期链'),
    'Entangled-pair-chains': ('Color pairs and degeneracy', '颜色对和简并度'),
    'Isospectral-spin-chains': ('Isospectral rotations', '等谱旋转'),
    'Flat-band-superconductivity': ('Projected interactions', '投影相互作用'),
    'Quantum-Hall-ferromagnets': ('The Coulomb ferromagnet at filling one', '填充因子为一的库仑铁磁体'),
    'Nearly-flat-band-ferromagnetism': ('Hopping disorder and spin waves', '跃迁无序与自旋波'),
    'Lieb-lattice-superconductivity': ('Three-band Hubbard model on the Lieb lattice', 'Lieb 格子上的三带 Hubbard 模型'),
    'Three-body-gaps': ('Three-body gap and external certificates', '三体谱隙和外部证书'),
    'Three-body-compression': ('Compression in the Moore–Read model', 'Moore–Read 模型的压缩能'),
    'Contact-interaction-compression': ('Local occupation bounds', '局域占据数界'),
    'Torus-zero-modes': ('Zero modes on tori', '环面零模'),
    'Higher-genus-zero-modes': ('Higher genus and transport', '高亏格曲面与输运'),
    'Read-Rezayi-zero-modes': ('Read–Rezayi zero modes', 'Read–Rezayi 零模'),
    'Quasihole-Berry-holonomy': ('Transport and curvature', '输运与曲率'),
    'Haffnian-low-energy-spectrum': ('Low-energy spectrum', '低能谱'),
    'Haffnian-thermodynamics': ('Counting states', '低能态计数'),
    'Quantum-Hall-area-laws': ('Real-space cuts', '实空间切口'),
    'Quantum-Hall-residual-entropy': ('Residual entropy', '残余熵'),
    'Quantum-Hall-activation': ('Thermal activation', '热激活'),
}


def read(name):
    return (ROOT / name).read_text(encoding='utf-8-sig')


def refresh():
    data = json.loads(read(CAT))
    for row in data:
        for lang in ('en', 'zh'):
            entry = row[lang]
            md = read(row['path'] + '/' + entry['file'])
            entry['title'] = re.search(r'^# (.+)$', md, re.M)[1]
            entry['abstract'] = re.search(r'^\*\*(?:Abstract\.|摘要)\*\*[ 　](.+)$', md, re.M)[1]
            sections = re.findall(r'^## (\d+)\. (.+)$', md, re.M)
            expected = [str(n) for n in range(1, len(row['section_sources']) + 3)]
            if [s for s, _ in sections] != expected:
                raise ValueError(f"Check the section map for {row['id']} {lang}")
            entry['sections'] = [v for _, v in sections[1:-1]]
    return data


def home(data, zh):
    key = 'zh' if zh else 'en'
    lang = '.zh-CN' if zh else ''
    title = '数学物理' if zh else 'Mathematical Physics'
    if zh:
        lead = (f'[English](README.md) · [论文提要](overview.zh-CN.pdf) · [分篇目录](CONTENTS.zh-CN.md) · [整套下载]({DOWNLOAD}) · [版本沿革](history.zh-CN.md)\n\n'
                f'本集收录 {len(data)-1} 篇量子多体研究手稿及 1 篇微扰量子色动力学工作稿，均有中英文版。题目链接至中文 PDF，编号链接至各节与补充材料。旧稿 02、06、10 分别并入 01、05、08，详见[章节对照](history.zh-CN.md)。')
        notes = f"""## 版本和复现

[附证与复算程序](supplementary/)按研究对象归档。[配对态零温熵](drafts/Paired-state-entropy/)仍有未证步骤，单列为工作草稿。AI 系统参与了推导、写作、翻译和核验。本版对 04、07、08 和 15 的证明作了独立的模型辅助复核，并附[可复算的有限尺寸检验](BUILD.md#selected-scientific-checks)。文稿未经正式同行评议。

[第 17 篇](preprints/EEC-NNLO/)保留了 [EEC-NNLO](https://github.com/tawanerguo-cn/EEC-NNLO) 的源码和提交历史。[复算说明](preprints/EEC-NNLO/REPRODUCE.md)区分了小角系数、对数上界和需另行下载的 [v20 数值档案]({EEC})。

[编译和检查](BUILD.md) · [双语目录数据]({CAT}) · [参考文献](references/bibliography.json) · [新旧编号对照](history.zh-CN.md)

## 许可

原创内容按 [MIT + NO CLAUDE（MITNC-1.0）](LICENSE) 发布。第三方材料沿用各自条款，见 [Seidel 与 Tang 的证书归档](supplementary/Three-body-gaps/公开证书/)、[EEC 许可](preprints/EEC-NNLO/source/LICENSE)和[第三方软件声明](preprints/EEC-NNLO/source/eec_nnlo/refs/NOTICE.md)。"""
    else:
        lead = (f'[中文](README.zh-CN.md) · [Overview (PDF)](overview.pdf) · [Catalogue](CONTENTS.md) · [Downloads]({DOWNLOAD}) · [History](history.md)\n\n'
                f'This collection contains {len(data)-1} manuscripts on quantum many-body systems and a working paper on perturbative QCD. Each title links to the English PDF and each number to the bilingual text and supporting material. Papers 02, 06 and 10 are now part of 01, 05 and 08 respectively. See the [section concordance](history.md).')
        notes = f"""## Sources and reproduction

[Supplementary material](supplementary/) includes longer proofs, computer checks and research notes. The [draft on paired-state entropy](drafts/Paired-state-entropy/README.en.md) has an open proof step and is listed separately. AI systems contributed to the derivations, writing, translation and checks. Separate AI-assisted reviews of proofs in 04, 07, 08 and 15 are accompanied by [finite checks](BUILD.md#selected-scientific-checks). The manuscripts have not undergone formal peer review.

[Paper 17](preprints/EEC-NNLO/) preserves the files and Git history of [EEC-NNLO](https://github.com/tawanerguo-cn/EEC-NNLO). Its [reproduction guide](preprints/EEC-NNLO/REPRODUCE.md) distinguishes coefficient tests, logarithmic bounds and the regression using the [v20 data archives]({EEC}).

[Build and checks](BUILD.md) · [Bilingual index]({CAT}) · [Bibliography](references/bibliography.json) · [Concordance with the first edition](history.md)

## License

Original contributions are distributed under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE). Third-party materials retain their own terms. The [Seidel–Tang archive](supplementary/Three-body-gaps/公开证书/) covers text and data under CC BY 4.0 and software under MIT. See the [EEC license](preprints/EEC-NNLO/source/LICENSE) and [notices](preprints/EEC-NNLO/source/eec_nnlo/refs/NOTICE.md) for the imported code, including GPL-3.0-or-later components."""
    rows = ['# ' + title, lead]
    for p in data:
        if p['id'] in GROUPS:
            rows.append('## ' + GROUPS[p['id']][2 if zh else 1])
        item = p[key]
        folder = p['path'] + '/'
        alt = p['en' if zh else 'zh']['pdf']
        rows.append(f"[{p['id']}]({folder}README{lang}.md) [{item['title']}]({folder}{item['pdf']}) "
                    f"· [TeX]({folder}{item['tex']}) · [{'English' if zh else '中文'}]({folder}{alt})")
    return '\n\n'.join(rows + [notes])


def contents(data, zh):
    key = 'zh' if zh else 'en'
    lang = '.zh-CN' if zh else ''
    rows = ['# 论文目录' if zh else '# Catalogue of manuscripts',
            '[首页](README.zh-CN.md) · [English](CONTENTS.md) · [提要 PDF](overview.zh-CN.pdf) · [版本沿革](history.zh-CN.md)' if zh else
            '[Home](README.md) · [中文](CONTENTS.zh-CN.md) · [Overview (PDF)](overview.pdf) · [Version history](history.md)']
    rows.append(' · '.join(f'[{v[2 if zh else 1]}](#{v[0]})' for v in GROUPS.values()))
    for p in data:
        n = p['id']
        if n in GROUPS:
            g = GROUPS[n]
            rows.append(f'<a name="{g[0]}"></a>\n\n## {g[2 if zh else 1]}')
        entry = p[key]
        root = p['path'] + '/'
        alt = p['en' if zh else 'zh']
        for previous, (target, _, _, _) in MERGED.items():
            if target == n:
                rows.append(f'<a name="paper-{previous}"></a>')
        rows.extend([f'<a name="paper-{n}"></a>\n\n### {n}. [{entry["title"]}]({root}README{lang}.md)',
                     entry['synopsis'],
                     f"[PDF]({root}{entry['pdf']}) · [TeX]({root}{entry['tex']}) · "
                     f"[{'正文' if zh else 'Text'}]({root}{entry['file']}) · "
                     f"[{'English' if zh else '中文'}]({root}{alt['pdf']})"])
    return '\n\n'.join(rows)


def guide(p, zh):
    key = 'zh' if zh else 'en'
    file = p[key]
    name = file['file']
    number = p['id']
    alt = p['en' if zh else 'zh']
    lang = '.zh-CN' if zh else ''
    sections = (['引言'] if zh else ['Introduction']) + file['sections'] + (['结论'] if zh else ['Conclusions'])
    out = ['# ' + file['title'],
           f"[PDF]({file['pdf']}) · [REVTeX]({file['tex']}) · "
           f"[{'正文' if zh else 'Full text'}]({name}) · "
           f"[{'English' if zh else '中文版'}]({'README.md' if zh else 'README.zh-CN.md'}) · "
           f"[{'论文目录' if zh else 'Catalogue'}](../../CONTENTS{lang}.md#paper-{number})",
           '## 摘要' if zh else '## Abstract', file['abstract'],
           '## 目录' if zh else '## Contents',
           '\n'.join(f"{n}. [{section}]({name}#sec-{n})" for n, section in enumerate(sections, 1))]
    if number == '17':
        out.append('## 计算材料' if zh else '## Calculation and data')
        if zh:
            out.append(f"""[复算说明](REPRODUCE.md)列出各项检验所需的输入。原 [EEC-NNLO 源码](source/)保留在提交 c78d590 的状态。

- [NNLO 计算记录](source/eec_nnlo/STATUS_v20.md)列出全角分布的求值限制及 C 参数矩的数值差异。[恢复程序](fetch_results.py)可从 [v20 的 30 个分卷]({EEC})恢复原始数值文件。
- [小角系数表](source/eec_nnlo/results/v22rjoin.json)给出第二个幂修正的 21 个系数。[四粒子簇检验](rr3/check.py)用[补齐的十张分项表](rr3/inputs/)复算其中一个双实发射分支。这两项复算均无需下载 v20 分卷。
- [高阶推导](source/eec_n3lo_logs/INDEX.md)逐项说明哪些对数次数界已经得到，哪些依赖附加假设。任意阶全色上界仍未解决。""")
        else:
            out.append(f"""The [reproduction guide](REPRODUCE.md) lists the inputs for each test. The [original EEC-NNLO tree](source/) retains the files from revision c78d590.

- The [NNLO calculation notes](source/eec_nnlo/STATUS_v20.md) describe the limitations of the numerical evaluation and the discrepancy in the C-parameter moment. The [loader](fetch_results.py) restores the [30 v20 archives]({EEC}).
- The [coefficient table](source/eec_nnlo/results/v22rjoin.json) contains the 21 coefficients of the second power correction. The [four-parton cluster check](rr3/check.py) reassembles one double-real branch from [ten restored tables](rr3/inputs/). Both tests run without the v20 archives.
- The [higher-order derivations](source/eec_n3lo_logs/INDEX.md) specify the hypotheses on logarithmic degree. The full-color bound $k-1$ at arbitrary order $k$ remains open.""")
    else:
        out.append('## 补充材料' if zh else '## Supplementary material')
        out.append('\n'.join(f"- [{LABELS[Path(d).name][int(zh)]}](../../{d}/)" for d in p['supplements']))
        if number in TESTS:
            folder, script, english, chinese = TESTS[number]
            check = f'../../supplementary/{folder}/checks/{script}'
            out.append(f'[{"有限尺寸检验" if zh else "Finite check"} · {chinese if zh else english}]({check})')
        if number == '11':
            out.append('平面不等式及其证书来自 [Seidel 和 Tang](../../supplementary/Three-body-gaps/公开证书/)。本篇第一部分研究如何把该估计转移到闭曲面。' if zh else
                       'The planar inequalities and certificates are due to [Seidel and Tang](../../supplementary/Three-body-gaps/公开证书/). Section 2 studies their transfer to closed surfaces.')
        if number == '16':
            out.append('[配对态的完整熵曲线](../../drafts/Paired-state-entropy/)尚待证明。' if zh else
                       'The full entropy curve for paired states remains open. See the [working notes](../../drafts/Paired-state-entropy/README.en.md).')
    out.append(('## 引用' if zh else '## Citation'))
    out.append((f"《{file['title']}》，数学物理手稿集，第 {number} 篇（2026）。[第三版]({BASE}/tree/{EDITION}/{p['path']})。" if zh else
               f"*{file['title']}*. Mathematical Physics, manuscript {number} (2026). [Third edition]({BASE}/tree/{EDITION}/{p['path']})."))
    out.append(('[编译说明](../../BUILD.md) · [版本对照](../../history.zh-CN.md)' if zh else
                '[Compilation](../../BUILD.md) · [Edition concordance](../../history.md)'))
    return '\n\n'.join(out)


def history(data, zh):
    rows = ['# 版本沿革' if zh else '# Version history',
            '[首页](README.zh-CN.md) · [目录](CONTENTS.zh-CN.md) · [English](history.md)' if zh else
            '[Home](README.md) · [Catalogue](CONTENTS.md) · [中文](history.zh-CN.md)']
    if zh:
        rows.append(f"""## 第三版

[本版]({DOWNLOAD})保留第二版的引用编号。原 02、06、10 的主要定理、推导和附证并入下表所列章节。量子多体部分现有 {len(data)-1} 篇手稿。第 17 篇作为 QCD 工作稿单列，C 参数矩的数值偏差仍待解释。

第 04 篇区分了已有的电荷隙下界与本文的尖锐下界。第 07 篇明确低能逼近所需的尺寸阈值。第 08 篇补充了混合场导数及半填充下极限次序的变分比较。第 15 篇给出致密磁通的适用范围和从双模矩到熵下界的推导。""")
    else:
        rows.append(f"""## Third edition

The [third edition]({DOWNLOAD}) retains the second-edition identifiers. The table locates the results, proofs and supplements of the three merged manuscripts. The many-body collection now comprises {len(data)-1} papers. Paper 17 remains a separate QCD working paper with an unresolved numerical discrepancy in the C-parameter moment.

Paper 04 distinguishes the sharp charge-gap bound from earlier lower bounds. Paper 07 specifies the size threshold in the low-energy approximation. Paper 08 includes the mixed field derivatives and a variational comparison of the two orders of limits at half filling. Paper 15 gives the range of minimal fluxes and the argument from two-mode moments to the entropy bound.""")
    current = {item["id"]: item for item in data}
    changes = [("| 第二版 | 第三版 | 章节 |" if zh else "| Second edition | Third edition | Sections |"),
               "| --- | --- | --- |"]
    for old, (target, lo, hi, folder) in MERGED.items():
        entry = current[target]
        lang = entry["zh" if zh else "en"]
        source = entry["path"] + "/" + lang["file"]
        earlier = f"{BASE}/tree/papers-v2/preprints/{folder}"
        links = []
        for sec in range(lo, hi+1):
            links.append(f"[{sec-lo+2} → {sec}]({source}#sec-{sec})")
        changes.append(f"| [{old}]({earlier}) | [{target}. {lang['title']}]({source}) | " + " · ".join(links) + " |")
    rows.append("\n".join(changes))
    rows.append("旧 10 的式 (3.1) 归入新 08 的式 (4.5)，新 (7.1) 给出三个算子的动量表示。" if zh else
                "Equation (3.1) of the former paper 10 is incorporated in (4.5) of paper 08. Its new (7.1) gives the momentum representation of three operators.")
    if zh:
        rows.append(f"""## 第二版与第一版

[第二版]({V2})按物理问题编为 17 篇中英文手稿。同一论证中的模型定义、引理、主定理、推广和数值核对共同构成一篇文章。第 01 篇第 7 节还纳入了原放在附证中的多尺度证明。新公式号的第一部分为所在节号，例如 (5.3) 表示第 5 节的第 3 式。

[第一版]({ARCHIVE})按推导阶段形成 22 个专题下的 68 份文稿。[第一版 PDF 和 TeX]({BASE}/releases/tag/manuscripts-2026-12-30)及旧版引文均可追溯。对照表按第三版正文顺序排列，每个旧编号指向新稿中的对应节。引言、结论和若干证明已重写，故两版公式号不能直接互换。""")
    else:
        rows.append(f"""## Second and first editions

The [second edition]({V2}) organizes the material around 17 physical questions. Each manuscript integrates the model, estimates and applications that enter its main argument. Section 7 of paper 01 incorporates a multiscale proof previously found in the supplements. In an equation number such as (5.3), the first integer identifies the section.

The [first edition]({ARCHIVE}) recorded the derivations as 68 texts in 22 groups. The [original PDFs and TeX sources]({BASE}/releases/tag/manuscripts-2026-12-30) remain available. The entries below follow the order in the third edition. Each first-edition identifier links to its corresponding section in the current text. Introductions, conclusions and parts of the proofs have been rewritten, so equation numbers need to be checked in the cited edition.""")
    table = (['| 本版 | 旧编号对应的新稿章节 |', '| --- | --- |'] if zh else
             ['| Paper | Earlier identifiers linked to the corresponding sections |', '| --- | --- |'])
    for p in data:
        entry = p['zh' if zh else 'en']
        file = p['path'] + '/' + entry['file']
        links = []
        for i, source in enumerate(p['section_sources'], 2):
            label = source if source in p['sources'] else ('多尺度附证' if zh else 'multiscale supplement')
            links.append(f'[{label}]({file}#sec-{i})')
        table.append(f"| [{p['id']}]({p['path']}/{entry['pdf']}) | " + ' · '.join(links) + ' |')
    rows.append('\n'.join(table))
    full = BASE + '/commit/c78d590bbea529acb19878022f325fb7df381eff'
    if zh:
        rows.append(f"""## EEC 项目

[第 17 篇](preprints/EEC-NNLO/README.zh-CN.md)沿用 [EEC-NNLO](https://github.com/tawanerguo-cn/EEC-NNLO) 的四次提交。[合并]({BASE}/commit/b789f86)保留了 [c78d590]({full}) 的 12,508 份源文件。另见 [v22 系数]({BASE}/commit/cdbd788)、[v20 数据]({EEC})和[最初的许可声明]({BASE}/commit/03927b0)。""")
    else:
        rows.append(f"""## EEC history

[Paper 17](preprints/EEC-NNLO/) retains the four original [EEC-NNLO](https://github.com/tawanerguo-cn/EEC-NNLO) commits. The [merge]({BASE}/commit/b789f86) preserved all 12,508 files at [c78d590]({full}). See also the [v22 coefficients]({BASE}/commit/cdbd788), [v20 data]({EEC}) and [original license notices]({BASE}/commit/03927b0).""")
    return '\n\n'.join(rows)


def supplements(data):
    papers = defaultdict(list)
    for p in data:
        for name in p['supplements']:
            papers[name].append(f"[{p['id']}](../{p['path']}/)")
    intro = """# Supplementary material

[Catalogue](../CONTENTS.md) · [中文目录](../CONTENTS.zh-CN.md)

The directories below contain proof details, scripts and research notes. Several papers use the same material. Links to the first edition preserve the numbering used in the notes. See the [concordance](../history.md) for the corresponding sections in this edition.

附证中沿用旧编号的正文链接指向第一版，所对应的新章节见[版本对照](../history.zh-CN.md)。EEC 的计算记录与数据保留在[第 17 篇](../preprints/EEC-NNLO/)的目录中。

| Paper | Material | 内容 |
| --- | --- | --- |"""
    out = [intro]
    for folder, ids in papers.items():
        label = Path(folder).name
        eng, cn = LABELS[label]
        out.append(f"| {', '.join(ids)} | [{eng}]({label}/) | {cn} |")
    return '\n'.join(out)


# When a title wraps, break at a phrase boundary in the printed overview.
WRAP = {
    '03': 'in two projected', '04': 'of the quantum Hall', '05': 'in a quantum Hall',
    '08': 'on the dimerized', '09': 'and low-temperature', '11': 'in the lowest',
    '12': 'in Moore–Read', '13': 'for a moving', '14': 'for the Haffnian',
    '15': 'for the densest', '16': 'in fractional', '17': 'for the small-angle',
}


def overview(data, zh):
    key = 'zh' if zh else 'en'
    engine = 'xelatex' if zh else 'pdflatex'
    fonts = (r"""\usepackage{xeCJK}
\setCJKmainfont[BoldFont=FandolSong-Bold.otf]{FandolSong-Regular.otf}
\renewcommand{\abstractname}{摘要}
\linespread{1.14}""" if zh else
             r"""\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\frenchspacing""")
    name = '数学物理手稿提要' if zh else 'Mathematical physics manuscripts'
    lead = ('本集收录十三篇量子多体研究手稿和一篇微扰量子色动力学工作稿。多体部分讨论自旋链的低能谱、晶格电子的磁性和超导性，以及量子霍尔态的压缩能、绝热输运、纠缠和热力学。题目链接至全文，编号沿用第二版。' if zh else
            'Thirteen manuscripts address spectra of spin chains, magnetism and superconductivity in lattice models, and the energy, transport, entanglement and thermodynamics of quantum Hall systems. A separate working paper concerns the small-angle energy–energy correlation in massless QCD. Each title links to the full text. The numbering follows the second edition.')
    top = r"""% !TeX program = @ENGINE@
\documentclass[aps,prb,preprint,tightenlines,notitlepage,amsmath,amssymb,nofootinbib]{revtex4-2}
@FONTS@
\usepackage{needspace}
\usepackage[unicode,hidelinks,bookmarksopen=true]{hyperref}
\hypersetup{pdftitle={@TITLE@}}
\setlength\emergencystretch{3em}
\clubpenalty=5000 \widowpenalty=5000
\raggedbottom
\makeatletter
\AtBeginDocument{\def\frontmatter@abstractwidth{.91\textwidth}}
\let\paperabstractblock\frontmatter@abstract@produce
\def\frontmatter@abstract@produce{%
 \begingroup\let\preprintsty@sw\@secondoftwo\paperabstractblock\endgroup}
\makeatother
\begin{document}
\pagestyle{plain}
\title{@TITLE@}
\begin{abstract}
@ABSTRACT@
\end{abstract}
\maketitle
\thispagestyle{plain}"""
    top = top.replace('@TITLE@', name).replace('@ABSTRACT@', lead).replace('@ENGINE@', engine).replace('@FONTS@', fonts)
    body = [top]
    for p in data:
        n = p['id']
        entry = p[key]
        title = entry['title']
        url = BASE + '/blob/main/' + p['path'] + '/' + entry['pdf']
        if n in ('04', '08', '13'):
            body.append(r'\clearpage')
        if n in GROUPS:
            body.append(r'\section{' + GROUPS[n][2 if zh else 1] + '}')
        line = n + '.~' + title
        if not zh and n in WRAP:
            line = line.replace(' ' + WRAP[n], r'\hfill\break\hspace*{1.25em}' + WRAP[n], 1)
        heading = r'\texorpdfstring{\href{' + url + '}{' + line + '}}{' + n + '. ' + title + '}'
        body.append(r'\subsection*{' + heading + '}\n' + entry['synopsis'])
    return '\n\n'.join(body + [r'\end{document}'])


def documents(data):
    yield CAT, json.dumps(data, ensure_ascii=False, indent=2)
    for zh in (False, True):
        sfx = '.zh-CN' if zh else ''
        yield 'README' + sfx + '.md', home(data, zh)
        yield 'CONTENTS' + sfx + '.md', contents(data, zh)
        yield 'history' + sfx + '.md', history(data, zh)
        yield 'overview' + sfx + '.tex', overview(data, zh)
        for p in data:
            yield p['path'] + '/README' + sfx + '.md', guide(p, zh)
    yield 'supplementary/README.md', supplements(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Test generated files without writing')
    args = parser.parse_args()
    changed = []
    for name, content in documents(refresh()):
        path = ROOT / name
        text = content.strip() + '\n'
        if path.is_file() and read(name) == text:
            continue
        changed.append(name)
        if not args.check:
            path.write_text(text, encoding='utf-8', newline='\n')
    if changed:
        print(('Stale' if args.check else 'Updated') + ' files:', ', '.join(changed))
    else:
        print('Catalogue, front matter and guides are current.')
    return int(args.check and bool(changed))


if __name__ == '__main__':
    raise SystemExit(main())
