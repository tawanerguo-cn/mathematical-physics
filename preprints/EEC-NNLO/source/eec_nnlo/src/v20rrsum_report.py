"""Regenerate the displayed RR tables from the current, validated source snapshot."""
from pathlib import Path
from v20rrsum import results,points,colors,physical,get,digest,D
import argparse,subprocess,sys

root=results.parent
def report():
    out=get('v20rrsum')
    cov=get('v20rrsum_coverage')
    chk=get('v20rrsum_check')
    pole=get('v20rrsum_poles')
    for archive in (pole,cov):
        for name,h in archive['sha256'].items():
            assert digest(name)==h,('stale archive',name)
    def block(z):return cov['blocks'][out['sources'][z]['coverage']]
    def name(z):return 'C 权' if z=='C_parameter'else z
    def num(x):
        # Tiny Laurent-circle residuals are printed explicitly, even near symbolic zeros.
        v=D(x)
        return format(v,'.10g')if v else '0'
    def table(labels,rows):
        return '\n'.join('|'+ '|'.join(map(str,row))+'|'for row in (labels,['---']+['---:']*(len(labels)-1),*rows))
    labels=[r'\(b^{-4}\)',r'\(b^{-3}\)',r'\(b^{-2}\)',r'\(b^{-1}\)',r'\(b^0\)']
    def row(v):return [num(x)for x in v]
    key='0.5'
    main=block(key)
    n=main['covered']['families']
    missing=main['quartet_M0_M1_without_finite']
    detail=('中点已有包容双矩但仍缺固定角常数的 1+4 编号为 '+'、'.join(map(str,missing))+'。'
            if missing else '同分量 1+4 的 58 个编号在中点均已算到有限项。')
    ns=len(out['common_ids'])
    common_id=set(out['common_ids'])
    total_raw=sum(t['records']for t in get('v20ledger_partition')['rows']if t['index']in common_id)
    by_group=[(k,v)for k,v in cov['blocks'].items()]
    for k,v in by_group:assert chk['checked_blocks'][k]==[v['covered']['families'],v['covered']['records']]
    pilot='、'.join(map(str,cov['excluded_pilots']))
    lines=[
        '# 裸 RR 汇总数表','',
        '与[推导及复现方法](v20rrsum.md)、[机读五阶表](../results/v20rrsum.json)和[逐色缺口](../results/v20rrsum_coverage.json)使用相同约定。',
        r'各列按 \(b=-\epsilon\) 排列。只有 Fff 在全部五体树上严格为空。S 的已算子和为零，S 的原始输入全部在未算集合内。','',
        '## 中点按颜色分解','',
        f'中点已纳入 {n} 形、{main["covered"]["records"]} 条记录。缺口为 {630-n} 形、{main["uncovered"]["records"]} 条，含剩余 497 个连通形状。'
        f'{detail}'+(f'另存的未验收试算编号为 {pilot}。'if pilot else ''),'',
        table(['颜色']+labels,[[c,*row(out['values'][key][c])]for c in (*colors,physical)]),'',
        '## 九角和 C 权的三色五味子和','',
        '下表每行纳入该投影已经验证的所有编号，覆盖集合可能随角度改变。','',
        table(['投影','形状','记录']+labels,[[name(z),block(z)['covered']['families'],block(z)['covered']['records'],
                *row(out['values'][z][physical])]for z in points]),'',
        f'固定十个投影的公共集合后，共有 {ns} 形、{total_raw} 条。以下各行可以直接逐角比较。','',
        table(['投影']+labels,[[name(z),*row(out['common_values'][z][physical])]for z in points]),'',
        '## 未解部分应满足的负幂约束','',
        '以每个角的实际覆盖集合为准。开角从三切主部反推，C 权引用全 RR 的前三极。详细来源与独立检验见[极点表](../results/v20rrsum_poles.json)。','',
        table(['投影']+labels[:-1],[[name(z),*row(pole['points'][z]['uncovered_required'][physical]),*(['未取']if z=='C_parameter'else [])]for z in points]),'',
        '## 数值与符号检查','',
        f'- 将中点各组总数直接相加，与逐形累加的最大缩放差为 {num(chk["independent_block_sum_shift"])}。',
        f'- 直接投影每个编号的五个高阶极点，按 FFF、FFA、FAA、FFf、FAf 排列，非零形状数为 '+ '、'.join(str(len(pole['nonzero_ids'][c]))for c in colors[:5])+'。',
        f'- 对新增的同分量 1+4 形状，完成 {pole["comparisons"]["per_id"]} 项逐形、逐色的开角高极对照。最大缩放差为 {num(pole["scaled_maxima"]["per_id"])}。',
        '- 编号 30、170 的 FAf 三极逐形先作 C 权再展开，分别比先取开角三极再积分多 1/36 和 −1/36，两项在本表相消。两条路径的数值核对见[先积分的 C 权](../results/v20rrsum_moments.json)。',
        f'- 同样五项中，已解形状子和的最大缩放差为 {num(pole["scaled_maxima"]["covered"])}，余下编号的直接积分与极点约束的最大缩放差为 {num(pole["scaled_maxima"]["uncovered"])}。',
        f'- 新增子表中所保留的六、五阶极点数值最大绝对值为 {num(out["max_abs_extra_b_m6_m5"])}。数值误差只给复算差，未给严格界。','']
    path=root/'derivations'/'v20rrsum_table.md'
    path.write_text('\n'.join(lines),encoding='utf8')
    print(path)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--refresh',action='store_true')
    a=p.parse_args()
    if a.refresh:
        for s in ('src/v20rrsum.py','src/v20rrsum_poles.py','tests/v20rrsum_check.py'):
            subprocess.run([sys.executable,str(root/s)],cwd=root,check=True)
    report()

