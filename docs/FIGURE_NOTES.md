# FIGURE_NOTES_FINAL — PeerJ 最终上传图件打包说明

任务：把已重绘的 Figure 1 / Figure 2 处理成 PeerJ 可直接上传的最终图件（task-5）。
数值一个未改；只做页面尺寸、栅格化、PeerJ 图内文字合规三类变换。
本文件不包含论文正文或图注文字（图注由 Lead 另行撰写；见 §4、§8a）。

---

## 1. 上传文件（4 个，`submission_staging\peerj_upload\figures\`）

| 文件 | 字节 | SHA-256（前 16 位） | 一句话规格 |
|---|---|---|---|
| `Figure 1.pdf` | 85,702 | `55a2f9d5dfc794b6` | 单页 612×792 pt 矢量，图内容 6.5 in 宽居中 |
| `Figure 1.png` | 150,941 | `44b0e57dfeead8b2` | 3000×1404 px，白底，461.5 dpi |
| `Figure 2.pdf` | 82,062 | `d3db1c18757a56b5` | 单页 612×792 pt 矢量，图内容 6.5 in 宽居中 |
| `Figure 2.png` | 69,134 | `dcbe69682fc950b3` | 3000×1090 px，白底，461.5 dpi |

文件名严格带空格：`Figure 1.pdf` / `Figure 1.png` / `Figure 2.pdf` / `Figure 2.png`。

可编辑矢量源（不进上传目录，放 GitHub 仓库）：
`submission_staging\github_repo\protein-distogram-input-controls\figures\source\`
- `Figure1.svg`（468×219 pt，60 个活文字节点，0 个文字转路径）
- `Figure2.svg`（468×170 pt，12 个活文字节点）
- `build_peerj_figures.py` + `build_report_peerj.json`（本次打包脚本与实测报告，便于复现/审计）

---

## 2. PDF / PNG 规格（PyMuPDF 实测）

| 项目 | Figure 1 | Figure 2 |
|---|---|---|
| PDF 页面 | **612.0 × 792.0 pt**（US Letter） | **612.0 × 792.0 pt** |
| 页数 | 1 | 1 |
| 图内容尺寸 | 6.5 × 3.04 in（468 × 219 pt） | 6.5 × 2.36 in（468 × 170 pt） |
| 内容放置框 | x 72.0–540.0，y 286.5–505.5（水平/垂直居中） | x 72.0–540.0，y 311.0–481.0 |
| 实际墨迹 bbox | 79.11, 290.76 → 538.86, 498.19 pt | 86.60, 329.00 → 534.00, 472.69 pt |
| 四边留白（实际） | 左 79.11 / 右 73.14 / 上 290.76 / 下 293.81 pt | 左 86.60 / 右 78.00 / 上 329.00 / 下 319.31 pt |
| 最小留白要求 | 70.87 pt（2.5 cm）→ **全部满足**（最小 73.14 pt） | **全部满足**（最小 78.00 pt） |
| 矢量 | 173 条矢量绘图路径，**0 张位图** | 35 条矢量绘图路径，**0 张位图** |
| 字体 | Arial Regular + Arial Bold，**子集内嵌**（Type0/Identity-H） | 同左 |
| PNG | **3000 × 1404 px**，RGB，白底（四角 255,255,255），461.5 dpi | **3000 × 1090 px**，同左 |

PNG 由该矢量 PDF 栅格化得到（scale = 3000 px / 468 pt = 6.41026 px/pt，即 461.538 dpi），
再按内容放置框裁剪到恰好 3000 px 宽；不是位图放大。PDF 元数据标题已改为对应图注标题
（`Figure 1. Distributions of saved per-protein (per-chain) input contrasts` /
`Figure 2. Saved seed-mean contrasts across the three fixed families`）。

---

## 3. 源数据列（与重绘版完全相同，未改）

| 图 | 文件 | 实际使用的列 | 行数 | 用途 |
|---|---|---|---|---|
| Figure 1 | `...\02_submission\figure_data\Figure1_data.csv` | `family`, `mean_difference`（`sample_id` 仅核对唯一性） | 1324 | 直方图、均值线、n、min/max 注解 |
| Figure 2 | `...\02_submission\figure_data\Figure2_data.csv` | `family`, `seed`, `mean_difference` | 9 | 3 种子均值点、族均值 |

- 区间端点仍取正文 **Table 2** 现有数值（A `[0.0165, 0.0442]`、B `[0.0368, 0.0510]`、C `[0.0502, 0.0809]`），未新算。
- 图内数值与上一版（`_annotation_task\figs`）逐项一致：n = 512 / 512 / 300；
  族均值 = 0.030124 / 0.044084 / 0.064373；面板注解 full range：
  A `[−1.188, 1.401]`、B `[−0.915, 0.410]`、C `[−0.265, 1.395]`；
  Figure 2 九个种子均值点未变。**本次没有新增、删除或改动任何数值。**

---

## 4. PeerJ 图内文字合规变换

**已删除（图内不再有 figure title / figure legend 文字块）：**
1. Figure 1 底部 legend 整块（`saved mean (seeds pooled)` 与 `95% percentile interval (Table 2)` 两行、含色块样例）；
2. Figure 2 底部两行 legend 整块（`saved seed mean (filled = recorded label): ●20261023 ■20261024 ▲20261025`、
   `○□△ = inferred seed labels (recent-PDB)`、`family mean with 95% CI (Table 2)`）；
3. Figure 2 行 C 下方的灰色注记 `3 inferred seed labels (frozen loop)`；
4. 两图本来就没有内嵌 figure title（Figure 2 的旧内嵌标题在上一轮已删除）。

**保留（按任务要求逐项确认存在）：**
- A/B/C 面板字母与标题（Figure 1）、A/B/C 行标签与族名（Figure 2）；
- Figure 1 每面板注解 `n = …; full range […]`；
- 坐标轴标题：Figure 1 `saved per-protein (per-chain) effect (nats)`、Figure 2 `saved seed-mean effect (nats)`；
  Figure 1 y 轴 `count`；两图 x 轴刻度数字；
- Figure 1 三个 inset 的 `full range` / `log10 count` 两行标注及其刻度；
- Figure 2 的 x 轴刻度、行标签、均值竖线与灰色区间条（图形符号本身保留，含义由图注解释）。

**因此：** 图内现存的线型/形状编码（黑实线=均值、灰带/虚线=95% 区间、填充形状=记录种子、
空心形状=recent-PDB 推断种子标签、实心色=族）**必须**由正文图注解释——这段文字已由 Lead 撰写，不在本文件内。

---

## 5. 与上一版（`_annotation_task\figs\Figure{1,2}_revised.*`）的差异

| 项目 | 上一版 | 本最终版 |
|---|---|---|
| 画布/页面 | 6.5×3.21 in / 6.5×2.69 in 独立画布 | **US Letter 612×792 pt 页面**，图内容 6.5 in 宽四边居中 |
| 图内 legend | 两图底部均有 legend 文字块 | **全部删除**（PeerJ 要求） |
| Figure 2 行 C 注记 | `3 inferred seed labels (frozen loop)` | **删除** |
| Figure 2 内容高度 | 6.5×2.69 in（含 legend） | 6.5×2.36 in（去 legend 后） |
| PNG | 1950 px 宽 / 300 dpi | **3000 px 宽 / 461.5 dpi**，从矢量 PDF 栅格化 |
| SVG | `_annotation_task\figs\Figure{1,2}_revised.svg` | 复制到 GitHub `figures/source/Figure1.svg`、`Figure2.svg` |
| 字体/颜色/几何/数值 | Arial 7–8 pt、Okabe–Ito 蓝橙紫 | **完全不变** |

`_annotation_task\figs` 下的原始文件**未被修改**（只读使用）。

---

## 6. PeerJ / 任务校验清单（实测结果）

| 检查项 | 结果 |
|---|---|
| PDF 页面 = 612×792 pt | ✅ 两图均 612.0×792.0 |
| 图 bbox 在 70.87–541.13 pt 内 | ✅ Figure 1 x 79.11–538.86；Figure 2 x 86.60–534.00 |
| 四边留白 ≥ 2.5 cm（70.87 pt） | ✅ 最小 73.14 pt（Figure 1 右侧） |
| 矢量保留、无位图 | ✅ 173 / 35 条矢量路径，0 张位图 |
| PNG 宽 = 3000 px | ✅ 3000×1404、3000×1090 |
| PNG 白底 | ✅ 四角 (255,255,255) |
| 无 figure title / 无 legend 文字 / 无 inferred 注记 | ✅ 文本提取 + 禁用词检查均为空 |
| 文字重叠 / 文字越界（脚本内版式审计） | ✅ 0 / 0 |
| 字体 Arial 7–8 pt | ✅ 不变（最小 7 pt） |
| 未新增或改动数值 | ✅ 见 §3 |

---

## 7. 复现方式

```powershell
& 'C:\Users\LENOVO\AppData\Local\Programs\Python\Python314\python.exe' `
  'D:\protein_recovery_work\submission_staging\github_repo\protein-distogram-input-controls\figures\source\build_peerj_figures.py'
```
- 脚本由只读的 `_annotation_task\pylibs\build_figures.py` 派生，仅改"页面/输出/PeerJ 图内文字"三处：
  US Letter 页面（`show_pdf_page` 矢量放置）、PNG 3000 px 栅格化、删除 legend 与 Fig2 行注。
- 原始 CSV 只读；无随机数；数据读取路径写死为 portable 包路径。
- 实测报告（页面、bbox、留白、PNG 尺寸、审计）：同目录 `build_report_peerj.json`。

---

## 8. 注意 / 局限（供 Lead 决策）

1. **图注是必需的**：图内 legend 已按 PeerJ 要求删除，一切线型/形状含义只能由图注解释（Lead 已写）。
   Figure 2 空心标记 = recent-PDB 推断种子标签这一点也必须由图注说明，否则读者无法与记录种子区分。
2. **PDF 上下留白很大**（约 290 pt / 320 pt）：这是"US Letter 页面 + 图内容 6.5 in 居中 + 四边 ≥2.5 cm"的直接结果，
   属正常投稿排版；如 PeerJ 上传系统更偏好紧贴图内容的 PDF，可另出 6.5×3.04 in / 6.5×2.36 in 无页边版（未要求，未做）。
3. **PDF 文本复制**：PyMuPDF 自定义字体的 ToUnicode 会把少数字符映射为等价码位（如 `;`→U+037E、空格→U+00A0），
   显示/打印完全正确；需要干净可编辑文字请用 `figures/source/*.svg`。
4. **GitHub `figures/source/` 里的额外文件**：`build_peerj_figures.py`、`build_report_peerj.json` 是为了复现与审计而放的；
   若仓库不希望收录构建脚本，可删除这两个文件，不影响 4 个上传文件。
5. **文件名带空格**：按任务要求保留空格。若上传系统拒绝空格，可改名为 `Figure1.pdf` 等，内容不变。
6. 本打包不涉及 Supplement / 正文 / 图注文字，也未改 `_annotation_task` 下任何文件。
