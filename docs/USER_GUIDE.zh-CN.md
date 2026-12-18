# FrameTrace 2.1.0 使用指南

FrameTrace 根据组装序列、转录本注释或蛋白投影，以及同一样本的比对读段，审核提前终止密码子（PTC）和移码候选。它只读输入，将证据和判定写入新目录。每项判定限于指定转录本的局部序列。程序不会改写组装，也无法单独证明基因功能丧失。

有 GFF3 就从 `scan` 开始，已有合格的候选表可以直接运行 `audit`。只有在具备可按 ID 对照的独立真值时，才用 `benchmark` 估计实际误判率。完整选项、输入校验和统计定义见 [英文命令参考](CLI_REFERENCE.md)。

## 安装

需要 Python 3.11 或更高版本。`pip` 会按包声明安装 `pysam>=0.22`。以下命令使用 POSIX shell，建议先创建独立环境。

```sh
python -m venv .venv
. .venv/bin/activate
```

**从本地 wheel 安装**时，在存放 wheel 的目录执行下列命令。

```sh
python -m pip install ./frametrace-2.1.0-py3-none-any.whl
```

**从干净源码包安装**时，先解压，再进入包含 `pyproject.toml`、`src/` 和 `config/` 的目录。两种安装方式选一种即可。

```sh
python -m pip install .
```

默认内置 NCBI 翻译表 1。如需其他表，在源码目录使用 `python -m pip install ".[genetic-codes]"`，或在已装 wheel 的环境中补装 `python -m pip install "biopython>=1.80"`。检查当前环境，`frametrace --version` 应输出 `FrameTrace 2.1.0`。若终端找不到入口，可用 `python -m frametrace --version` 检查是否选对了解释器。

## 从示例读懂三个结果

使用源码包里的示例时，在源码根目录运行下面的脚本。若安装的是 wheel，另从相同版本源码包取得示例脚本。它会生成合成数据和索引，并运行扫描、审核和评分。请给它一个尚不存在的目录。

```sh
python examples/smoke.py demo-run
```

先查看以下三处。这个例子专门检验程序能否识别一个由读段支持的恢复等位。

|文件|预期结果|
|---|---|
|`demo-run/scan/candidates.tsv`|一个候选 `ptc:101:ptc:t`，`start=100`，`ref=TAG`，`alt=.`|
|`demo-run/audit/audit.json`|`label` 为 `ASSEMBLY_POLISHING_ERROR`，`reason_code` 为 `EXACT_RESCUE_SUPPORTED`|
|`demo-run/benchmark/metrics.json`|`assembly_error_recall` 为 1/1。`false_error_rate` 的分母为 0，`rate` 与 `wilson_95_ci` 均为 `null`|

逐步重跑时复用示例生成的输入，并将输出写到新的 `replay/` 下。若使用自己的数据，请替换输入路径。每次的 `--out-dir` 都必须尚不存在，包括空目录。

```sh
frametrace scan --fasta demo-run/assembly.fa --gff demo-run/annotation.gff3 --out-dir replay/scan

frametrace audit --fasta demo-run/assembly.fa --candidates replay/scan/candidates.tsv --bam hifi=demo-run/hifi.bam --out-dir replay/audit

frametrace benchmark --truth demo-run/truth.tsv --predictions replay/audit/audit.tsv --out-dir replay/benchmark
```

### 坐标为什么差一位

示例的 GFF3 使用从 1 开始的闭区间。正链 CDS 从第 92 位到第 109 位，其中第 101–103 位是内部终止密码子 `TAG`。候选表的 `start` 从 0 开始，区间为 `[start, start + len(ref))`，这里是 `[100,103)`。扫描生成的 ID 中则使用 `start + 1`。请原样保留 ID，用单独的 `start` 和 `ref` 确定区间。

读段中的密码子为 `TCG`。最小差异是 `[101,102)` 上的 `A>C`，因此审核结果中的 `rescue_allele` 可写作 `ptc:101:A>C`。这里的 101 是**从 0 开始的变异位置**，而候选 ID 里的 101 是**从 1 开始的密码子起点**。两个数恰好相等。`alt=.` 表示扫描时尚无指定恢复序列，审核可以根据读段识别符合条件的有义密码子。

## 换成自己的数据

### 准备参考、注释和候选表

- 提供 FASTA 和已有的非空 `.fai`。默认在 FASTA 路径后追加 `.fai`，索引在其他位置时传 `--fasta-index`。
- `scan` 接受九列 GFF3 及其 `.gz` 文件。请核对转录本 `ID`、CDS 的 `Parent`、链和 phase。用 miniprot 投影时保留 `##PAF` 行及 `cg`、`cs` 标签。FrameTrace 本身不执行蛋白投影。
- 同时查看 `scan_unlocalized.tsv` 或 `scan_unlocalized.json`。跨剪接点的终止密码子、无法确定位置的移码及无效投影等会按 `reason_code` 记录。候选表为空也不能据此断言没有异常。
- 自备候选表时使用带表头的 UTF-8 TSV。必需列为 `id`、`chrom`、`start`、`ref`、`alt`、`kind`、`transcript`。可选列 `strand` 默认为 `+`，`metadata` 默认为空 JSON 对象。优先直接传递扫描器的完整输出，保留翻译表和投影信息。

以下示例仅展示必需字段，列之间使用制表符。

```tsv
id	chrom	start	ref	alt	kind	transcript
ptc:101:ptc:t	ptc	100	TAG	.	ptc	t
```

`id` 必须唯一，`kind` 取 `ptc` 或 `frameshift`。负链转录本也按 FASTA 正向填写 `ref` 和 `alt`，用 `strand=-` 指定编码方向。`ref` 必须与 FASTA 一致。**空的 `alt` 表示删除，点号表示恢复序列未知**。已知的移码恢复等位与 `ref` 的长度差不能是 3 的倍数。请事先确认指定转录本确有相应编码异常。

### 准备比对证据

所有 BAM 应来自同一样本，并使用同一版参考，按坐标排序且带有 BAI 或 CSI。请独立核验样本来源、序列字典和参考摘要。每个角色只能传入一个 BAM。增加平台时重复 `--bam`，例如在示例审核命令中追加 `--bam illumina_wgs=wgs.bam`。禁止将同一文件充作不同平台。

|角色|准备要点|
|---|---|
|`hifi`、`ont`|保留次比对、主次比分数和真实的比对程序头。使用 minimap2 时保留 `--secondary=yes`，`-N` 取正整数，建议保留 `--eqx`。同一分子的读名应一致，不同分子避免重名|
|`illumina_wgs`|完整参考字典。每条参加审核的主比对都需要可检查的竞争信息，如 `AS/XS`、`s1/s2`、有评分的次比对或可用的 `XA`。两端按片段计一次，冲突计入噪声|
|`illumina_rnaseq`|完整参考字典。用 `RG` 与 `LB` 区分文库。唯一比对需要 `NH=1`，跳过局部窗口的剪接比对不计票。RNA 可为 HiFi 恢复提供辅助证据，单独使用时保留未决|

有可比的单拷贝基线时，为相应平台传入正的有限深度，如 `--baseline-depth hifi=42.5`。这里的数值仅演示格式。请用同一样本、同一读池和参考的实测值。省略时该平台不会检查相对深度升高。

## 读懂审核报告

在当前开发版源码中，`audit` 会把候选表保留在内存中，再按输入顺序逐条写入 TSV 和 JSON。多份 BAM 使用同一条参考序列时，程序只计算一次该序列的 M5 摘要，仍会逐份核对 BAM。请在输出目录的上一级预留足够空间。所有报告和校验文件写完后，程序才会生成最终目录。

先查看 `audit.tsv` 每行的 `label` 与 `reason_code`，再从 `audit.json` 对应记录的 `details.policy_block`（如有）、`details.platforms` 和 `platform_evidence` 检查原因。

|标签|解释|
|---|---|
|`CONFIRMED_TRUE_LOF`|DNA 证据支持组装中的异常等位，解释范围限于该转录本|
|`HETEROZYGOUS_LOF`|DNA 证据支持异常与恢复等位共存|
|`ASSEMBLY_POLISHING_ERROR`|HiFi 等证据支持精确恢复，建议人工复核相应组装片段|
|`PLATFORM_DISCORDANT_UNRESOLVED`|各平台的判定或恢复等位冲突|
|`AMBIGUOUS_PARALOG_OR_MAPPING`|低比对质量、竞争比对或异常深度提示定位有歧义|
|`INSUFFICIENT_EVIDENCE_UNRESOLVED`|深度、链平衡、局部序列、噪声或策略条件不足|

最后三类都属于弃权。没有扫描命中、没有预测行和已经输出未决标签是三种不同情况。评分时要保留这种区别。

### 先核对分母

`called_depth = lof + rescue + other`，`raw_anchored_depth = called_depth + noisy`。正反链计数按此顺序排列。各平台分开判读。默认参与 DNA 判定的平台各需至少 20 个可判分子，且每链至少 5 个。噪声占已锚定分子的比例上限为 HiFi 和 Illumina 10%、ONT 30%。

单 HiFi 判为组装抛光错误另需至少 **35** 个可判分子。若 `reason_code=LOW_EFFECTIVE_DEPTH` 且 `details.policy_block=SINGLE_PLATFORM_HIFI_MIN_DEPTH`，阻断来自这个额外门槛。默认配置下，同聚物长度达到 5 时，单 HiFi 无法判为抛光错误。满足深度也仍须通过比例、置信上限和歧义检查。

### 2.1 版的三道护栏

1. **完整窗口序列重复出现**。按完全相同的局部歧义序列分组，逐组检查，包括小于最大组的序列。查看 `local_exact_veto`。
2. **同一个侧翼插入或删除重复出现**。即使其他差异把完整序列分成多组，同一侧翼内左归一化后的共同事件仍可触发 `local_event_veto`。事件可能共用分子，不能直接累加支持数。
3. **锚定失败**。`anchor_failure_fraction` 检查跨完整窗口的分子中侧翼编辑超限的比例。`structural_anchor_failure_fraction` 另计异常锚定和在缺失侧软剪切的分子。任一比例超过 25% 即阻止抛光错误判定。无分母时为 `null`。

对于缩小过窗口的 miniprot G 事件，还应检查 `details.original_windows`。原始窗口中的否决信号仍然有效。恢复判定还会检查双链异常等位支持、竞争比对和 HiFi 的单侧置信上限。局部复发提示歧义，其本身不能证明存在另一条真实单倍型。

## 评分、退出码与复核

`truth.tsv` 需要 `id` 和 `expected_label` 两列。预测表需要 `id` 和 `label`，建议保留 `reason_code`。每张表中的 ID 都须唯一，并逐字匹配。未知真值请留空。示例的合成真值如下。

```tsv
id	expected_label
ptc:101:ptc:t	ASSEMBLY_POLISHING_ERROR
```

`false_error_rate`（FER）统计真值为 `CONFIRMED_TRUE_LOF` 或 `HETEROZYGOUS_LOF` 的行中被判为 `ASSEMBLY_POLISHING_ERROR` 的比例。分母包含这些真值中的弃权和漏检。若只关心纯合真值，请查看 `false_error_rate_by_truth.CONFIRMED_TRUE_LOF`。`abstention_rate` 的分母则是全部已输出预测。结合 `site_scores.tsv`、`confusion.tsv` 和 `missing_predictions` 一起解读。没有合格真值时无法估计相应 FER，合成样例也不能代表真实材料的错误率。

|情况|程序行为与处理|
|---|---|
|正常完成|退出码 0。即使所有候选都未决，运行仍可成功|
|参数错误、输出目录已存在、索引缺失或常见输入校验失败|退出码 2。检查标准错误，修正输入后换用新的输出目录|
|真值表有 ID 缺少预测|`benchmark` 写完报告后默认返回 2。预先将漏检纳入评估设计时可传 `--allow-scan-misses`，此时仍计漏检，正常返回 0|

成功完成的每个步骤都生成 `INPUT_MANIFEST.tsv`、`PARAMETERS.json`、`run.log` 和 `SHA256SUMS.txt`。保存这些文件用于复核。输入清单含本机绝对路径，公开分享前请检查敏感信息。
