
你是一名资深单细胞生物信息学与流程工程专家。请基于我现有的草稿代码，为我的 GitHub 仓库 `scPipline`（模块目录 `workflows/03_cnv/`）重构并编写一套**生产级、百样本可扩展、可断点续跑的 Snakemake 单细胞 CNV 分析流程**。

### 一、核心业务需求与逻辑规范

1. **输入与样本拆分（Step 1: `scripts/01_prepare_inputs.R`）**
   - 读取单细胞整合对象（支持 Seurat `.qs` / `.rds`，兼容 Seurat v4 与 v5 的 `JoinLayers` / `layer="counts"` 读取）。
   - 表达矩阵细胞名格式默认为 `{sample}_{raw_barcode}`。在拆分时：
     - **严禁直接覆盖掉样本前缀**。`count_matrix` 和 `sample_annotation.tsv` 中的主键 `cell_id` 必须严格保持原始全局唯一 ID（`{sample}_{raw_barcode}`）。
     - 在 `sample_annotation.tsv` 中额外保留 `raw_barcode` 列（通过去除 `^{sample}_` 前缀精确还原，若与 BAM 中 `-1` 后缀不一致可通过 `config.yaml` 开关控制补齐），专供 BAM/Numbat 使用。
   - 按 `orig.ident`（可在 `config.yaml` 指定列名）拆分为单个样本文件夹 `data/input_{sample}/`。
   - 对单样本执行基因与细胞过滤（如 `rowSums(counts) > 0`、`colSums(counts > 0) >= 200`）时，**必须同步过滤 `counts` 和 `sample_annotation`**，保证细胞完全一一对应。
   - 优先保存稀疏矩阵（如 `counts.rds` 供 R 工具直接读取，同时输出轻量 10x `.mtx.gz` + `genes.tsv.gz` + `barcodes.tsv.gz` 供 `infercnvpy` 与 `pileup_and_phase` 读取），避免 `as.matrix()` 写超大稠密 `.txt` 导致 OOM。

2. **智能参考细胞选择与“纯肿瘤外部对照”兜底机制（核心要求）**
   - 配置文件 `config.yaml` 定义正常参考细胞白名单（优先）或恶性/待测关键词黑名单（`bad_patterns`），以及最小内部参考细胞数阈值 `min_internal_ref_cells`（默认 100）。
   - **情况 A（样本内正常对照充足）**：样本内参考细胞数 `>= min_internal_ref_cells` 时，优先使用本样本自身正常细胞作为参考；若参考细胞过多（如 > 2000），可按细胞类型分层下采样并固定随机种子，以加速计算。
   - **情况 B（纯肿瘤或正常对照不足）**：严禁把肿瘤群当保底参考！自动从全队列其他样本的正常细胞中构建共享**外部二倍体参考池**（`external_ref_pool`，可按同批次/同测序平台优先分层抽样，固定随机种子），将其计数矩阵与注释临时拼入该样本的输入中，同时在 `sample_annotation.tsv` 中新增两列：
     - `is_external_ref`（`TRUE` / `FALSE`）
     - `ref_source`（`internal` / `external`）
   - 在下游汇总该样本结果时，**必须过滤掉 `is_external_ref == TRUE` 的细胞**，防止外部参考细胞在不同样本中被重复写入最终总表。
   - 拆分脚本同时自动生成全队列总控表 `01_meta/sample_manifest.tsv`（包含：`sample_id, n_cells, n_obs_cells, n_internal_ref, ref_source, bam_path, has_bam`），**Snakefile 必须读取该 manifest 表驱动任务**，而非仅靠 `glob` 扫目录。

3. **多工具分样本 CNV 推断（Step 2）**
   所有工具按 `{sample}` 独立运行，输出目录结构清晰（`results/output_{sample}/{tool}/`），并**同时保留原始数值型 CNV 评分/矩阵与离散型恶性推断标签**：
   - **CopyKAT**（`scripts/02_run_copykat.R`）：
     - 支持 `with_ref`（传入 `ref_groups` 对应正常细胞 ID）和 `no_ref`（自动模式）两种模式，通过参数显式切换，不要隐式复用同一脚本不传参。
     - 保留 `CNA_results`、`CNA_raw_results_gene_by_cell`、预测标签（aneuploid/diploid）以及每个细胞的定量 CNV score（如基因级 CNV 平方均值 / 绝对均值）。
   - **InferCNV（R）**（`scripts/02_run_infercnv.R`）：
     - 支持配置 `gene_pos`、线程数、`cutoff`、是否开启 HMM；保留 `infercnv.observations.txt`、HMM 状态文件，并额外计算并导出每个细胞的连续型 `cnv_score` 和基于正常参考分布分位数的恶性推断结果。
   - **infercnvpy（Python）**（`scripts/02_run_infercnvpy.py`）：
     - 直接读取单样本稀疏矩阵 + 注释 + `gene_pos`（GTF 或基因坐标表）；保存 `infercnvpy_obj.h5ad`、热图 `heatmap.png`，以及包含 `cell_id, cnv_score, cnv_leiden, cnv_status` 的标准制表符结果文件。
   - **Numbat（条件触发，仅限存在对应 BAM 的样本）**：
     - 根据 `sample_manifest.tsv` 中的 `has_bam == TRUE` 自动筛选出有 BAM 的样本集合 `BAM_SAMPLES`；没有 BAM 的样本自动跳过 Numbat，绝不报错阻塞流程。
     - **Step 2a（`scripts/02_run_pileup_phase.R` / shell）**：使用样本对应的 BAM 和 `raw_barcode`（不带样本前缀）运行 `pileup_and_phase`，输出 `allele_counts.tsv.gz`。
     - **Step 2b（`scripts/02_run_numbat.R`）**：结合表达矩阵与 `allele_counts.tsv.gz` 运行 Numbat（若为纯肿瘤样本，使用外部参考的表达谱 `lambdas_ref`）；输出 Numbat 完整对象、克隆表与 per-cell 后验概率表（`p_cnv`, `compartment_opt`, `clone_opt`）。
     - **细胞名强制对齐**：导出 Numbat 标准单细胞结果表时，**自动将 `raw_barcode` 还原/拼接为 `{sample}_{raw_barcode}`（严格匹配 `sample_annotation.tsv` 中的 `cell_id`）**，确保与 CopyKAT / InferCNV / infercnvpy 100% 键对齐。

4. **标准化单样本输出与全队列汇总（Step 3: `scripts/03_merge_cnv_results.R`）**
   - 每个工具在各自脚本末尾都必须额外输出一份统一格式的轻量标准表 `{tool}_standardized.tsv.gz`，至少包含：`cell_id, sample_id, tool, ref_source, cnv_score, cnv_call, extra_info`，且已剔除 `is_external_ref == TRUE` 的外部参考细胞。
   - 编写汇总规则 `merge_all`，将 100 个样本所有已运行工具的结果按 `cell_id` 宽表合并为 `results/summary/all_samples_cnv_merged.tsv.gz`（可直接 `left_join` 回 Seurat/AnnData），并输出按样本统计各工具恶性比例与一致性的 `results/summary/sample_cnv_qc_summary.tsv`。

### 二、工程与仓库规范要求

1. **目录结构**：生成完整文件树，包含：
   - `config.template.yaml`（集中管理所有路径、工具开关、Conda 环境名、线程、内存、基因坐标、Numbat SNP/Eagle 参考路径、参考细胞规则）
   - `Snakefile`：定义清晰的分模块目标规则：`prepare_all`、`copykat_all`、`copykat_noref_all`、`infercnv_all`、`infercnvpy_all`、`numbat_all`、`merge_all`、`all`，支持按需单跑某一工具，并支持 `--keep-going` 与 `--rerun-incomplete`。
   - `scripts/` 下所有 R/Python 脚本均支持独立 CLI 命令行参数（兼容 `snakemake` 对象或 `optparse`/`argparse`），严禁硬编码绝对路径。
   - 明确区分 R 环境（CopyKAT/InferCNV/Numbat）与 Python 环境（infercnvpy），在规则中支持配置 Conda 环境或可执行路径。
   - `README.md`（含快速运行命令示例与输入表格式说明）。
2. **修复我现有草稿中的所有已知问题**：包括变量名 `seurat_obj`/`scdata` 不一致、过滤细胞后 metadata 未同步、纯肿瘤错误取首群当参考、缺失 target rules 等。
3. **开发方式**：请先给出最终文件结构清单和 `config.template.yaml` 设计，再逐个输出完整可运行的代码文件，不要省略核心逻辑（禁止用 `# TODO` 敷衍）。

### 三、我的现有草稿与本地环境参考
- 当前工作目录习惯：`/home/jing/Desktop/snakemake/snakemake_cnv_pipeline/`（需解耦到 `config.yaml`，不要写死在代码里）
- Conda 环境参考：R 环境 `[填写你的R环境名，如 r_env2]`，Python infercnvpy 环境 `[填写你的Python环境名]`，Numbat 环境 `[如单独环境则填写]`
- 基因坐标文件：`[如 data/annotations/hg38_gencode_v27.txt]`
- BAM 目录命名方式：`[如 bam_dir/{sample}.bam 或提供一张 sample_bam_map.tsv]`
- Numbat 参考文件位置（gmap / snpvcf / paneldir）：`[填写路径，或先在 config 留占位符]`

以下是我的现有草稿代码供参考和重构：
[在此粘贴你刚才提供的 R 脚本和 Snakefile]
