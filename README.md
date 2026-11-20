# LoPanSV

**Low-depth Pangenome-based Structural Variant caller**
面向低深度长读长测序数据的泛基因组一致性验证 SV 检测系统

---

## 概述

LoPanSV 是一个**两段式**的结构变异检测工具，针对低深度（5×–15×）HiFi / ONT
长读长数据：

```
低深度 BAM ──▶ 前端检测 ──▶ 候选变异集 ──▶ 泛基因组一致性过滤 ──▶ 高质量 VCF
              (高召回，宽松)   (宽松召回)      (HPRC 图验证，收紧 FP)
```

- **前端**从比对结果中收集低支持度的弱信号（支持度 1–2），以召回率为优先目标；
- **后端**把这些候选变异拿到人类泛基因组参考联盟（HPRC）图上重新验证，
  用图空间的结构证据把假阳性筛掉。

两段之间是**职责解耦**的：前端不追求精度，后端不牺牲召回。实测在 HG002 5×
数据上，前端把 Recall 从原生工具的 62.3% 提到 81.9%，代价是引入大量假阳性；
后端再把这批假阳性压下去。

### 命名

**LoPanSV** = **Lo**w-depth + **Pan**genome + **SV** (Structural Variant)

> 早期 PPT / 中期考核表中使用的缩写是 **LoPG**，对应本工具 VCF 里的 ID 前缀
> `LoPG.`。两者指的是同一个项目。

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
| `--minsupport` | `auto` | 最小支持 read 数。`auto` = 按平台自适应（见下）；显式给值则按给定值 |
| `--seq-platform` | `hifi` | `hifi` / `ont`，决定 `minsupport` 与碎片合并的默认行为 |
| `--minsvlen` | 45 | 最小 SV 长度（bp） |
| `--merge-fragments` | `auto` | `auto` / `on` / `off`，是否把一个 indel 事件散落的碎片合并成一个观测 |

**平台自适应**（不显式给 `--minsupport` 时）：

| 平台 | minsupport | 碎片合并 |
|---|---|---|
| `hifi` | 恒为 1 | 开启 |
| `ont` | 平均深度 < 10 取 1，≥ 10 取 2 | 关闭 |

> 显式传 `--minsupport N` 时平台规则让位（按 N 生效）——与 `--merge-fragments`
> 同构（显式传参 > 平台默认）。

> ⚠️ **关闭碎片合并 ≠ 关闭检测**：碎片合并开启时，长度 < 40bp 的小 indel 唯一
> 的出口就是并入碎片组。关闭时按上游 Sniffles2 语义让每个 indel op **独立判断
> 长度**（够 40bp 照报，不够丢弃），而不是"小碎片全部丢失"。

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

## 工作原理

### 前端检测

把 BAM 按区域切给多个 worker 并行处理，每个 read 独立产出"观测"（lead）：

1. **读内聚合**（`leadprov.py`）—— 解析 CIGAR，把同一个 indel 事件散落的碎片
   合并成一个观测（平台可控）；
2. **跨读聚类**（`cluster.py`）—— 把不同 read 的观测按位置与长度聚成候选；
3. **定案与质控**（`sv.py` / `postprocessing.py`）—— 确定断点、长度、基因型，
   应用质量过滤（支持度、覆盖度变化、跨读一致性等），对插入生成共识序列。

低深度场景下前端刻意**放宽**：支持度阈值低到 1，碎片合并距离宽（500bp），
聚类参数也放宽 —— 目的只有一个，把被低覆盖度打碎的弱信号尽量捞回来。

### 后端泛基因组一致性过滤

核心思想是**用图空间的结构证据验证 call**，而不是重新比对到参考基因组。

```
候选 VCF ──▶ signature reads 提取（按 RNAMES 回查 BAM）
         ──▶ minigraph 比对到 HPRC rGFA → GAF
         ──▶ 解析 read 的 GAF 路径 → 定位覆盖 call 的「子路径」
         ──▶ 按平台判据判定 TP / FP / UNKNOWN
         ──▶ 聚合 → 过滤 VCF
```

**子路径**（`subpath_locator.py`）指 read ��图上比对路径中覆盖该 call 区间的那
一段。图里的节点分两类：`SR:i:0` 是参考节点（chm13 主干），`SR:i:>0` 是 pan
节点（群体变异形成的旁支气泡）。

**判据**（`subpath_judge.py`）—— HiFi 模式的 6 条规则：

| 规则 | 条件 | 判定 |
|---|---|---|
| 5 | body 完全落在 path 的 ref 跨度内的单个 gap 里 | DEL → TP（捷径），其它 → FP |
| 3 | 两端均被 ref 严格覆盖 + 不同节点 + 子路径含 pan 或 ref 跳过 | TP（捷径证据） |
| 7 | 一端 ref 严格覆盖 + 另一端无 + INS，pan run 总长与 svlen 相对误差 ≤ 0.3 | TP |
| 8 | 一端 ref 严格覆盖 + 另一端无 + DEL，另一端由 "ref id gap > 1" 造成 | TP（捷径证据） |
| 6 | body 整体落在 path 的 ref 跨度之外 | FP |
| 2 / 4 | 两端均 ref 严格覆盖（同一节点 / 无 pan 无跳过） | FP |
| — | 其余情况 | UNKNOWN（保守保留） |

ONT 模式用老版 A/B 规则（含 pan 即 TP / 跳过节点即 TP / cg 串大 I/D）。

**聚合规则**（两平台一致）：任一 read 判 TP → 整个变异 TP；全部 FP → FP；
含 UNKNOWN → UNKNOWN（保守保留）。UNKNOWN 保留是为了不误杀真变异。

---

## 性能

后端过滤在 2026-11-18 做过一次 P0 优化（**判据逻辑零改动**，只改数据表示与
进程调度层）：

| 指标 | 优化前 | 优化后 |
|---|---|---|
| 主进程峰值 RSS（ONT 形态基准） | 1434 MB | **105 MB**（13.7×） |
| 扫描 GAF 耗时 | 3.1 s | **0.3 s**（10×） |
| 总耗时 | 4.9 s | **1.3 s**（3.8×） |

服务器真机（HiFi 全流程）：内存占用 **100G+ → 40G+**，结果与优化前一致。

关键手法：`GafStore` 把 GAF 的 path/cigar 文本存进 `bytearray`、元数据存进
`array('q')`（避免每个 token 一个 Python str 对象的 8–10× 膨胀）；**共享只读
数据与解码缓存分离**（否则 worker 第一次写缓存就会把共享页私有化，CoW 共享
完全失效）；task 只传记录号而不传数据本体。

---

## 开发

### 测试

```bash
python3 test_leadprov_equivalence.py    # 前端 leadprov 等价性
python3 test_module_equivalence.py      # 前端模块等价性
python3 test_merge_fragments.py         # 碎片合并开关
python3 test_backend_perf_equiv.py      # 后端判据等价性
python3 test_pipeline_e2e.py            # 三模式端到端
```

`test_pipeline_e2e.py` 需要一个真实 BAM（用 `--bam` 或环境变量 `LOPG_TEST_BAM`
指定），后端比对用 stub minigraph 替代，因此测试机不必安装 minigraph。

### 模块结构

**前端**

| 模块 | 职责 |
|---|---|
| `lopg` | 入口：模式分派 + 四阶段调度 |
| `config.py` | 命令行解析 + 固定参数 |
| `leadprov.py` | CIGAR 解析，产出 read 级观测 |
| `cluster.py` | 跨读聚类 |
| `sv.py` | 断点/长度/基因型定案 |
| `postprocessing.py` | 质量过滤与插入共识 |
| `consensus.py` | 插入序列共识 |
| `vcf.py` | VCF 读写 |
| `parallel.py` | 多进程调度 |
| `snf.py` | 中间文件格式（多样本合并用） |
| `util.py` | 数值与诊断工具 |

**后端**

| 模块 | 职责 |
|---|---|
| `sv_pangenome_filter.py` | 过滤主流程（7 阶段） |
| `subpath_locator.py` | 子路径定位（path → chm13 投影） |
| `subpath_judge.py` | 判据（`SubPathJudge` / `SubPathJudgeLegacy`） |
| `sv_signature_fasta_direct.py` | signature reads 提取 |

### 两点约定

- **判据逻辑与检测逻辑的改动必须配套等价性测试**：只比对最终 verdict 会漏检
  "只影响 debug_info、不参与判定"的分支。这类分支需要在模块内部另做值级对比。
- **比对 VCF 前先归一化 `INFO/RNAMES` 的顺序**：该字段由 `list(set(...))` 生成，
  Python set 的迭代顺序随哈希随机化而变，两次运行的 read 名排列顺序不同。
  数量不一致是真问题，数量一致内容不同先查这里。

---

## 已知限制

- **ONT 判据基于老版 A/B 规则**（2026-07-14 版），与 HiFi 的 6 条规则不是
  同一套逻辑，两平台的判据行为不完全对称。
- **`lopg filter` 不支持"已有 GAF 直接过滤"**——要么重走 `--bam` 全流程，
  要么直接用 `sv_pangenome_filter.py` 的旧入口。
- **前后端日志风格不同**：前端是 Sniffles 风格的 `print`，后端是 logging 的
  `[n/7]` 阶段行。完整流程下两段日志先后出现，中间有 `Stage 1/2` / `Stage 2/2`
  分隔行。
- `subpath_locator` 的内置单元测试有一处断言与实现不符（基线同样失败），
  尚未修正。

---

## 致谢与许可

本项目基于 [Sniffles2](https://github.com/mfritsch/sniffles)（MIT License）
的算法框架独立重写而成。原始版权声明保留在 `LICENSE` 文件中。

```
Copyright (c) 2021 Moritz Smolka (original Sniffles2 code)
Copyright (c) 2026 LoPanSV project (modifications)
```

本项目以 MIT License 发布。
