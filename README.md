# LoPanSV

**Low-depth Pangenome-based Structural Variant caller**
面向低深度长读长测序数据的泛基因组一致性验证 SV 检测系统

---

## 概述

LoPanSV 是一个**两段式**的结构变异检测工具，针对低深度的 HiFi / ONT
长读长数据：

```
低深度 BAM ──▶ 前端检测 ──▶ 候选变异集 ──▶ 泛基因组一致性过滤 ──▶ 高质量 VCF
              (高召回，宽松)   (宽松召回)      (HPRC 图验证，收紧 FP)
```

- **前端**从比对结果中收集低支持度的弱信号（支持度 1–2），以召回率为优先目标；
- **后端**把这些候选变异拿到人类泛基因组参考联盟（HPRC）图上重新验证，
  用图空间的结构证据把假阳性筛掉。

两段之间是**职责解耦**的：前端不追求精度，后端不牺牲召回。实测在 HG002 低深度
数据上，前端把 Recall 从原生工具的 62.3% 提到 81.9%，代价是引入大量假阳性；
后端再把这批假阳性压下去。

---

## 安装

### 依赖

| 组件 | 版本 | 用途 |
|---|---|---|
| Python | ≥ 3.8 | — |
| [pysam](https://pysam.readthedocs.io/) | ≥ 0.20 | 读取 BAM |
| [cyvcf2](https://brentp.github.io/cyvcf2/) | ≥ 0.20 | 后端读写 VCF |
| [minigraph](https://github.com/lh3/minigraph) | 任意近期版本 | signature reads 比对到泛基因组图 |

```bash
pip install pysam cyvcf2
# minigraph 需单独编译安装，确保 minigraph 在 PATH 中
```

### 放置

本目录即完整发布包，把整个目录拷到服务器即可使用：

```
final_edition/
├── lopg                          # ← 唯一入口（可执行脚本）
├── config.py                     #   命令行解析与固定参数
├── leadprov.py  cluster.py  sv.py  postprocessing.py
├── consensus.py  vcf.py  parallel.py  snf.py  util.py
├── sv_pangenome_filter.py        #   后端过滤主程序
├── subpath_locator.py            #   子路径定位
├── subpath_judge.py              #   判据（HiFi 6 规则 / ONT 老版 A-B）
├── sv_signature_fasta_direct.py  #   signature reads 提取
├── test_*.py                     #   测试
└── LICENSE
```

---

## 使用

### 三种模式

```bash
# ① 只跑前端检测 —— BAM → 未过滤的候选变异集
lopg call -i sample.bam -v candidates.vcf.gz -t 32

# ② 只跑后端过滤 —— 候选变异集 → 过滤后的 VCF
lopg filter -i candidates.vcf.gz -o filtered.vcf.gz \
    --gfa hprc-v1.0-minigraph-chm13.gfa --bam sample.bam -t 32

# ③ 完整流程 —— BAM → 过滤后的 VCF
lopg -i sample.bam -v filtered.vcf.gz \
    --gfa hprc-v1.0-minigraph-chm13.gfa --bam sample.bam -t 32
```

完整流程等价于依次执行 `lopg call` 与 `lopg filter`，产物完全一致。

### 参数

#### `lopg call`（前端检测）

| 参数 | 默认 | 说明 |
|---|---|---|
| `-i, --input` | 必填 | 排序并索引过的 `.bam` / `.cram` |
| `-v, --vcf` | 必填 | 输出 VCF（`.gz` 结尾则自动 bgzip + 建 tabix 索引） |
| `-t, --threads` | 4 | 并行线程数 |
| `--minsupport` | `auto` | 最小支持 read 数。`auto` = 按平台自适应；显式给值则按给定值 |
| `--seq-platform` | `hifi` | `hifi` / `ont`，决定 `minsupport` 与碎片合并的默认行为 |
| `--minsvlen` | 45 | 最小 SV 长度（bp） |
| `--merge-fragments` | `auto` | `auto` / `on` / `off`，是否把一个 indel 事件散落的碎片合并成一个观测 |

#### `lopg filter`（后端过滤）

| 参数 | 默认 | 说明 |
|---|---|---|
| `-i, --input-vcf` | 必填 | 待过滤的候选 VCF |
| `-o, --output-vcf` | 必填 | 过滤后的 VCF |
| `--gfa` | 必填 | HPRC 泛基因组图（rGFA） |
| `--bam` | 必填 | 候选变异对应的 BAM |
| `-t, --threads` | 8 | **同时**用于 minigraph 比对线程数与判据多进程数 |
| `--seq-platform` | `hifi` | 判据选择：`hifi` = 6 条规则 body 几何 / `ont` = 老版 A/B 规则 |

> `--bam` 绕不开：signature 提取要从候选 VCF 的 `INFO/RNAMES` 回查 BAM 里的
> read 序列。

#### `lopg`（完整流程）

参数 = `lopg call` 的全部 + `--gfa` + `--bam`。

不带子命令直接调用 `lopg` **意为完整流程**。旧的 `lopg -i x.bam -v y.vcf`
形式（只跑检测）不再被接受——缺 `--gfa` 时会明确报错并提示改用 `lopg call`。

### 产物

完整流程（`-o filtered.vcf.gz`）在工作目录留下四个文件：

| 文件 | 内容 |
|---|---|
| `filtered.vcf.gz` (+ `.tbi`) | **最终产物** —— 过滤后的变异集 |
| `filtered.unfiltered.vcf.gz` | 前端检测出的候选集（未过滤） |
| `filtered.sig.fa` | signature reads（从 BAM 回查的候选支持 read 序列） |
| `filtered.gaf` | signature reads 比对到泛基因组图的结果 |

中间产物保留，是为了能复查中间状态、或在**不重跑前端**的前提下重跑过滤。

---

## 许可

本项目以 MIT License 发布，完整的许可文本见随包分发的 `LICENSE` 文件。

```
Copyright (c) 2026 LoPanSV project
```

