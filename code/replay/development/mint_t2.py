"""MINT T2: build integrated main/supplement/tables from the MREV1 author baseline, merge every applicable
consolidated-errata correction into the current text (no required addendum to read correct results), add the
three explicit questions, contribution paragraph, S16, and rebuild submission-candidate documents."""
import hashlib
import json
import re
from pathlib import Path

PROJ = Path(r'C:\Users\LENOVO\Documents\ChatGPT\proj')
WORK = PROJ / 'work' / 'protein_distance_study' / 'MINT_20261107_INTEGRATED_PORTABLE'
IN = WORK / 'input'
CUR = WORK / 'current'
AUTH = IN / 'author_packet' / 'manuscript'
OUT = CUR / '02_paper'
SUB = CUR / '02_submission'
OUT.mkdir(parents=True, exist_ok=True)
SUB.mkdir(parents=True, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def rd(p):
    return Path(p).read_text(encoding='utf-8')


def w(p, t):
    Path(p).write_text(t, encoding='utf-8')


def replace_between(text, start, end, new):
    i = text.find(start); assert i >= 0, start[:60]
    j = text.find(end, i); assert j >= 0, end[:60]
    return text[:i] + new + text[j:]


QUESTIONS = '''
### Questions addressed

The paper asks three questions. Q1: under the tested controls, how large is the saved negative-log-likelihood difference associated with complete amino-acid input relative to a constant-token input? Q2: what do the different input controls and frozen-predictor perturbations identify, and what do they not identify? Q3: how do training budget, target bins and aggregation change the interpretation of the comparison? Structural checks are treated only as a boundary on what the results can mean; they are not a fourth research objective.
'''

CONTRIB = '''
### Contribution: four concrete lessons

The contribution is a set of bounded, checkable lessons rather than a claim of a new general law. (1) Training with shuffled sequences and perturbing a frozen predictor are different estimands: the trainee's shuffled-input contrast and the frozen whole-shuffle response (0.0441 nats, conditional cluster interval [0.0368, 0.0510]) both reflect arrangement sensitivity, but neither isolates a residue-order mechanism. (2) At a fixed epoch count, sample size and update count are entangled: the 128-versus-1,024 contrast rose from 0.0092 to 0.0344 nats, while intermediate data extensions were not nested. (3) NLL aggregation changes the reported contrast (about 0.0301 nats for band-equal protein macro versus 0.0161 for pair-mean and 0.0141 for pooled pairs), and contact-ECE direction can reverse with weighting; an aggregation choice must therefore be named rather than treated as a neutral detail. (4) On a common physical-distance grid the 90-, 36- and 18-bin e20 contrasts (0.0245, 0.0173, 0.0089) are not a raw-NLL cross-task leaderboard. For each lesson, the practical error to avoid is comparing numbers produced under different input conditions, data sizes, weightings or target definitions as if they were interchangeable. These are observations from this saved benchmark, not universal rules.
'''

S16_MAIN = '''### Error scope and downstream checks

A later development-cache reconstruction mixed full-sequence and compressed node indices in 90 of 864 output dependencies. The current primary reanalyses read archived scalar NLL records and do not call that reconstruction entry, but complete historical runtime binding is unavailable, so this is a scope statement rather than end-to-end certification. Supplementary Table S16 lists the affected and non-affected result families, the evidence available for each, and the claims that can and cannot be retained. Under the decoder and intervention settings studied, a corresponding structural benefit was not established.
'''

E01_OLD = 'Low recall; no consistent structural benefit; not a validated community standard'
E01_NEW = 'Low recall; structural benefit remains unresolved under the recorded procedures; not a validated community standard'

DATA_FIELD_NOTE = '''### Data-field provenance used below

For P1, the saved original audit table has fields mode, seed, sample_id and macro_NLL; constant minus fullAA is formed by pairing the two modes on sample_id+seed and averaging the three fixed seeds per protein. mean_difference is a derived column of the current per-protein table, not a field of the original audit. For P2, S2_CORRECTED_PER_PROTEIN uses group=shuffle_all and the saved three fixed seed_R_json values; the saved R summary is already a repeat average and is not re-run here. For the artificial diagnostic, G_D_BY_OUTPUT has 48 rows with n_reps=3; the 144 figure counts matched triples, 432 individual arms and 13,824 pairs, not 144 independent outputs.
'''

AI_NOTE = '''The AI statement is a disclosure of roles, not an independence certificate. The statement hash in the audit binds the whole manuscript file; prior short hashes are not reused as if they were untouched evidence. Human authors retain responsibility for final verification and decisions; final author approval is not recorded.'''


def main():
    main = rd(AUTH / 'MAIN_MANUSCRIPT_MREV_CANDIDATE.md')
    supp = rd(AUTH / 'SUPPLEMENT_MREV_CANDIDATE.md')
    tabs = rd(AUTH / 'TABLES_MREV_CANDIDATE.md')
    # questions + contribution at end of introduction
    anchor = 'not a new folding architecture or a demonstration of sequence-order-specific structural recovery.'
    assert anchor in main
    main = main.replace(anchor, anchor + '\n' + QUESTIONS + CONTRIB, 1)
    # error scope paragraph
    main = replace_between(main, '### Error scope and downstream checks', '## Results', S16_MAIN + '\n')
    # Table 5 structural sentence (main + tables)
    main = main.replace(E01_OLD, E01_NEW)
    tabs = tabs.replace(E01_OLD, E01_NEW)
    # explicit structural boundary sentence in results/discussion area if variant exists
    main = main.replace('no consistent structural benefit', 'structural benefit remains unresolved')
    # supplement: data-field provenance after Scope and version
    supp = supp.replace('## Supplementary Table S1. Model and training endpoint matrix',
                        DATA_FIELD_NOTE + '\n## Supplementary Table S1. Model and training endpoint matrix', 1)
    # supplement: AI note before scope? append at top after title/scope intro
    supp = supp.replace('## Supplementary Table S1. Model and training endpoint matrix',
                        '### AI-assisted work scope\n\n' + AI_NOTE + '\n\n## Supplementary Table S1. Model and training endpoint matrix', 1)
    # S16 insertion before supplementary methods for ECE
    s16 = (CUR / 't1' / 'SUPPLEMENT_TABLE_S16.md').read_text(encoding='utf-8')
    supp = supp.replace('## Supplementary methods for ECE and reliability',
                        s16 + '\n## Supplementary methods for ECE and reliability', 1)
    # markdown table row for structural sentence in tables main table 5 lives in TABLES
    w(OUT / 'MAIN_MANUSCRIPT_INTEGRATED.md', main)
    w(OUT / 'SUPPLEMENT_INTEGRATED.md', supp)
    w(OUT / 'TABLES_INTEGRATED.md', tabs)
    # diffs against unique MREV1 author baseline
    import difflib
    for base_name, new_name in [('MAIN_MANUSCRIPT_MREV_CANDIDATE.md', 'MAIN_MANUSCRIPT_INTEGRATED.md'),
                                ('SUPPLEMENT_MREV_CANDIDATE.md', 'SUPPLEMENT_INTEGRATED.md'),
                                ('TABLES_MREV_CANDIDATE.md', 'TABLES_INTEGRATED.md')]:
        d = difflib.unified_diff(rd(AUTH / base_name).splitlines(keepends=True),
                                 rd(OUT / new_name).splitlines(keepends=True),
                                 fromfile='MREV1/' + base_name, tofile='INTEGRATED/' + new_name, n=3)
        w(OUT / (new_name.replace('.md', '_diff.txt')), ''.join(d))
    # submission docs
    w(SUB / 'TITLE_PAGE.md', '''# Title page

**Title:** Input controls and evaluation sensitivity in compact protein distogram models

**Author:** Rui Duan (College of Chemistry, Beijing Normal University, Beijing, China)

**Contact:** 2903037432@qq.com; ORCID: 0009-0002-4968-3546

**Version:** Integrated portable candidate (MINT_20261107_INTEGRATED_PORTABLE). Exploratory analysis of saved
experiments; not a new experiment, not author-approved, not journal-formatted, not A1/A1-F completion.
''')
    w(SUB / 'COVER_LETTER.md', '''# Cover letter (candidate; nothing submitted)

Dear Editor,

This manuscript asks how far a compact, sequence-only distogram model supports conclusions about
amino-acid input and evaluation choices. It combines controlled input comparisons with a traceable
reanalysis of saved scalar results. The paper reports a modest saved input-associated benefit, arrangement
sensitivity of selected frozen predictors, and substantial sensitivity to training budget, target bins and
aggregation. It also explains why the later confirmation stage was not started and where the later index
correction limits historical interpretation.

All intervals are post-hoc and conditional on saved predictions. The package includes the integrated
manuscript, supplementary tables, reproduction code, weights and the used saved tables. No submission,
upload or public deposition has occurred.
''')
    w(SUB / 'DECLARATIONS.md', '''# Declarations (candidate)

- **Data and code availability:** the portable resource package contains the integrated text, reproduction code,
  model weights, used saved tables and environment records. Public DOI/repository: NOT_AVAILABLE.
- **Funding:** NOT_RECORDED. **Competing interests:** NOT_RECORDED. **Author contributions:** NOT_RECORDED.
- **Ethics:** public protein structures; no human participants or animals.
- **AI use:** AI tools assisted planning, protocol drafting, code execution, statistical checks, drafting and
  document preparation under human direction; the author retains responsibility. Final author approval is not recorded.
- **Status:** exploratory candidate; old A1P status A1_NOT_STARTED_PREREQUISITE_FAILED / NUMERIC_NOT_READY and
  A1-F status A1F_NOT_STARTED_PREREQUISITE_FAILED are preserved; no A1-F effect or confirmation interval exists.
''')
    w(SUB / 'CONTRIBUTION_AND_SCOPE.md', '''# Contribution and scope

## Empirical contribution

The integrated manuscript states four bounded lessons: (1) trained shuffled-input controls and frozen-predictor
perturbations are different estimands; (2) fixed-epoch sample size and update count are entangled; (3) NLL
aggregation (band-equal protein macro vs pair-mean vs pooled pairs) changes the reported contrast, and
contact-ECE direction can reverse with weighting; (4) contrasts evaluated on a common physical-distance grid are
not a raw-NLL cross-task ranking.

## Scope and non-claims

The work is an exploratory reanalysis of saved scalar records from a compact benchmark. It does not establish a
residue-order mechanism, equivalence, absence of effect, a pure separation-range causal effect, a structural
advantage, sufficient power, or independent confirmation. NLL differences are not converted into angstroms or
contact-precision gains. Historical training/execution identity and original raw probability/label alignment are
not recovered; the corresponding boundaries are retained in the supplement and audit materials.
''')
    w(SUB / 'AUTHOR_README_zh.md', '''# 作者阅读说明（MINT 整合候选）

本目录是整合并稿候选，不是已投稿稿、不是作者认可、不是期刊合规、不是 A1/A1-F 完成。

- 主线：三个明确问题（Q1 完整氨基酸输入的保存 NLL 差；Q2 各控制/冻结扰动识别与不识别什么；Q3 训练预算、分箱与聚合如何改变解释）。
- 贡献段：四条有数据支撑的有限经验（shuffled 训练 vs 冻结扰动、固定 epoch 的样本量与更新数纠缠、NLL 聚合与 ECE 方向、共同距离网格不构成原始 NLL 排行榜）。
- 全部 MREV1 集中勘误已并入当前正文/补充/表，不再需要另读勘误附页；S16 为读者可读的影响矩阵。
- 三家族方向：P1/P3 constant−fullAA，P2 shuffled−original；均值为保存结果事后条件区间，不能写等效/无效应/独立确认。
- 结构结论统一为：“Under the decoder and intervention settings studied, a corresponding structural benefit was not established.”
- 旧 A1P 状态 A1_NOT_STARTED_PREREQUISITE_FAILED / NUMERIC_NOT_READY；A1-F 状态 A1F_NOT_STARTED_PREREQUISITE_FAILED；R1–R4 未执行、无 LOCK/ACK、坐标 GET 0。
- 经费、利益冲突、作者贡献、作者最终认可：NOT_RECORDED/NOT_CLAIMED；未知事实未补造。
''')
    state = json.loads((WORK / 'STATE.json').read_text(encoding='utf-8'))
    state['stage'] = 'T2'; state['stage_status']['T2'] = 'COMPLETED'
    for f in ('MAIN_MANUSCRIPT_INTEGRATED.md', 'SUPPLEMENT_INTEGRATED.md', 'TABLES_INTEGRATED.md'):
        state['verified_artifacts']['T2_' + f] = sha(OUT / f)
    state['next_action'] = 'T3: portable replay/figure code and comparisons; then T4 models/env/data'
    (WORK / 'STATE.json').write_text(json.dumps(state, indent=2, ensure_ascii=False), encoding='utf-8')
    (WORK / 'NEXT_ACTION.txt').write_text('T3: copy fixed M2 replay source and raw scalar inputs, run saved-result/bootstrap replay, generate all figures and comparisons; then T4.\n', encoding='utf-8')
    print(json.dumps(dict(main_bytes=(OUT / 'MAIN_MANUSCRIPT_INTEGRATED.md').stat().st_size,
                          supp_bytes=(OUT / 'SUPPLEMENT_INTEGRATED.md').stat().st_size,
                          main_sha=sha(OUT / 'MAIN_MANUSCRIPT_INTEGRATED.md'),
                          supp_sha=sha(OUT / 'SUPPLEMENT_INTEGRATED.md'),
                          errata_structural_merged=(E01_OLD not in main and E01_OLD not in tabs),
                          s16_in_supp=('Supplementary Table S16' in supp),
                          q_section=('Questions addressed' in main),
                          contribution=('Contribution: four concrete lessons' in main)), indent=2))


if __name__ == '__main__':
    main()
