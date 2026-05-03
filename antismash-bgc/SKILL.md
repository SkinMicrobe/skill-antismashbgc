---
name: antismash-bgc
description: >
  Tool skill for batch analysis of antiSMASH output directories. Use whenever the user provides
  an antiSMASH output directory (containing .region*.gbk files from biosynthetic gene cluster
  prediction) and wants to parse, summarize, or extract BGC (biosynthetic gene cluster) data.
  Triggers on phrases like: "antiSMASH result", "gbk files", "BGC analysis", "biosynthetic gene
  cluster", "protocluster", "secondary metabolite", "parse antiSMASH", "analyze .gbk", "genbank
  files", "multiple samples", "gene cluster distribution", ".region*.gbk", "region files", or when
  the user mentions antiSMASH output directories with nested sample folders and region files.
  This skill handles .region*.gbk file traversal to structured summary tables with sample, contig,
  region number, product, category, coordinates, length, and edge status.
---

# antiSMASH BGC Batch Analysis Skill

This skill parses antiSMASH output directories, extracts BGC information from `.region*.gbk` files,
and outputs a single unified summary CSV.

## Input Structure

antiSMASH 输出目录的典型结构：
```
input_dir/
├── sample_1/
│   ├── final.contigs.gbk      ← 不需要，忽略此文件
│   ├── k127_xxx.region001.gbk  ← 解析
│   ├── k127_xxx.region002.gbk  ← 解析
│   └── ...
├── sample_2/
│   └── ...
```

**关键规则：只解析 `*.region*.gbk` 文件，不解析 `final.contigs.gbk` 或其他非 region 文件。**
每个 `.region*.gbk` 文件代表**一个** BGC（biosynthetic gene cluster）。

## Output Format

统一输出一个 CSV 文件（默认 `bgc_summary.csv`），包含以下 9 个字段：

| 字段 | 来源 | 说明 |
|------|------|------|
| `sample` | `{parent_dir}_{contig}.region{nnn}` | 样本名，如 `CNP002131-1111525849475051_k127_8628.region001` |
| `contig` | 文件名提取 | 从 `k127_8628.region001.gbk` 提取 `k127_8628`（去掉 `.regionNNN.gbk` 后缀） |
| `region` | 文件名提取 | 从 `region001` 提取数字 `1` |
| `product` | `region` feature 的 `/product` qualifier | 第一个 product 值，如 `terpene-precursor`、`NRPS`、`T1PKS` |
| `category` | product 映射 | 大类：Terpene、NRPS、PKS、RiPP、Siderophore、Peptide、Indole、Other |
| `start` | `region` feature location | 区域起始坐标，如 `1` |
| `end` | `region` feature location | 区域结束坐标，如 `1295` |
| `length` | `end - start` | BGC 长度（bp） |
| `edge` | `region` feature 的 `/contig_edge` | `True` = 在 contig 边缘（不完整），`False` = 完整 |

### Category 映射表

| product 关键词 | category |
|---|---|
| `terpene`, `terpene-precursor` | Terpene |
| `nrps`, `nrps-like` | NRPS |
| `t1pks`, `t3pks`, `transatpks`, `pks` | PKS |
| `ripp`, `ripp-like`, `lanthipeptide`, `bacteriocin`, `lasso`, `thiopeptide`, `rre-containing`, `raS-ripp` | RiPP |
| `siderophore`, `ni-siderophore` | Siderophore |
| `glycopeptide`, `lipopeptide`, `ectoine`, `opine-like-metallophore` | Peptide |
| `indole`, `tryptophan` | Indole |
| 其他（如 `arylpolyene`, `hserlactone`, `cyclic-lactone-autoinducer`） | Other |

### antiSMASH 8 格式注意事项

- `/contig_edge` 是字符串 `"True"` 或 `"False"`（首字母大写），不是 Python 布尔值
- `/product` qualifier 可能有多个值，第一个存为 `bgc_type`，其余保留在 `product_all`
- **坐标优先使用 `##antiSMASH-Data-START##` header 中的 `Orig. start` / `Orig. end`**（原始 scaffold 坐标），因为 region 文件是从 scaffold 截取的子序列，BioPython location 为 0-based 截取坐标
- 文件名格式：`{contig}.region{NNN}.gbk`，region 编号固定为 3 位数字（如 `region001`）

## Workflow

**直接调用 skill 自带的解析脚本。** 不要自己写代码重写解析逻辑。

### Step 1 — 运行解析脚本

```bash
python3 <skill_dir>/scripts/parse_antismash.py <input_dir> -o <output_csv> [-v]
```

参数说明：
- `input_dir`：antiSMASH 输出目录（可以是嵌套样本子目录结构，也可以是平铺单目录结构）
- `-o <output_csv>`：输出 CSV 路径（**必填**，由用户指定）
- `-v/--verbose`：可选，打印每个文件的解析详情

脚本会自动：
- 递归发现所有 `*.region*.gbk` 文件（跳过 `final.contigs.gbk`）
- 自动识别嵌套/平铺目录结构
- 从 `##antiSMASH-Data-START##` header 提取原始 scaffold 坐标
- 输出 9 个标准字段 + 额外元数字段

### Step 2 — 解读输出

CSV 包含以下字段：

| 字段 | 来源 | 说明 |
|------|------|------|
| `sample` | 目录结构推断 | 样本名（嵌套结构取子目录名，平铺结构取输入目录名） |
| `contig` | 文件名提取 | 从 `xxx.region001.gbk` 提取 `xxx` |
| `bgc_type` | `region` feature 的 `/product` | 第一个 product 值 |
| `category` | product 映射 | 大类：Terpene、NRPS、PKS、RiPP、Siderophore、Peptide、Indole、Other |
| `start` / `end` | header 原始坐标优先 | 原始 scaffold 坐标，header 无则用 BioPython location |
| `length` | `end - start` | BGC 长度（bp） |
| `coord_source` | 检测来源 | `header`=从原始坐标提取，`biopython`=从文件内坐标提取 |
| `contig_edge` | `/contig_edge` qualifier | `True`=不完整（位于边缘），`False`=完整 |
| `bp_start` / `bp_end` | BioPython location | 文件内截取坐标（参考用） |

## 依赖

需要 `biopython` 和 `pandas`。如果缺失，请安装：
```bash
pip install biopython pandas
```

## 边界情况处理

- **没有找到 .region*.gbk 文件**：明确提示并退出
- **文件无法解析**：跳过并记录警告
- **缺失 qualifier**：使用空字符串或 `None`
- **多个 product 值**：取第一个，其余暂不输出

## 简化输出说明

本 skill 不生成任何可视化（PNG、图表等），只输出一个结构化的 CSV 汇总表。
如果需要额外的分析（如 top 候选、评分、图表），请明确告知。