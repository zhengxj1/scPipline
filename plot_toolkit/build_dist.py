#!/usr/bin/env python3
"""
自动将 plot_toolkit/R/ 与 plot_toolkit/py/ 下所有模块分别合并为 1 个 standalone 文件。
规则：
1. 仅锁定底层依赖文件的加载顺序，其余新增 .R / .py 文件自动按字母序合入；
2. 自动跳过 <= 10 字节的空占位文件；
3. 自动剥离同级模块之间的本地 import / source，并将 Python __future__ 导入置顶；
4. 自动检测跨文件重名函数并打印警告，防止静默覆盖。
"""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CONFIG_DIR = ROOT / "config"
DIST_DIR = ROOT / "dist"

# 开关：是否把 gene_sets.json 也直接塞进 R_all / py_all（True=彻底只有2个文件；False=额外保留独立 genesets 文件）
EMBED_GENESETS_IN_ALL = False
# 开关：是否清理 dist/ 下旧的分散 standalone 文件（如 R_composition_standalone.R）
CLEAN_STALE_DIST = True

# 仅需写“被其他文件依赖的底座文件”，新加的业务模块不需要改这里
PINNED_ORDER = {
    "R": [
        "project_style.R",
        "base.R",
        "io_and_preprocess.R",
    ],
    "py": [
        "project_style.py",
        "plot_primitives.py",
        "adata_utils.py",
        "base.py",
    ],
}


def load_json_if_exists(*candidates: str) -> dict | None:
    for name in candidates:
        p = CONFIG_DIR / name
        if p.exists() and p.stat().st_size > 2:
            return json.loads(p.read_text(encoding="utf-8"))
    return None


def collect_source_files(lang: str) -> list[Path]:
    ext = ".R" if lang == "R" else ".py"
    folder = ROOT / lang
    if not folder.exists():
        return []

    pinned = [folder / name for name in PINNED_ORDER.get(lang, []) if (folder / name).exists()]
    pinned_set = {p.resolve() for p in pinned}

    others = sorted(
        p for p in folder.glob(f"*{ext}")
        if p.resolve() not in pinned_set and not p.name.startswith("_")
    )
    # 跳过空占位文件（如 1 字节的临时文件）
    return [p for p in (pinned + others) if p.stat().st_size > 10]


def find_defined_functions(code: str, lang: str) -> list[str]:
    if lang == "py":
        return re.findall(r"^def\s+([A-Za-z_]\w*)\s*\(", code, flags=re.MULTILINE)
    return re.findall(r"^([A-Za-z_.][\w.]*)\s*(?:<-|=)\s*function\s*\(", code, flags=re.MULTILINE)


def clean_module_code(code: str, lang: str, sibling_stems: set[str]) -> tuple[str, list[str]]:
    """剥离同级本地引用，并提取 Python 的 __future__ 导入。"""
    future_lines: list[str] = []
    kept_lines: list[str] = []

    for line in code.splitlines():
        if lang == "py":
            if re.match(r"^\s*from\s+__future__\s+import\s+", line):
                future_lines.append(line.strip())
                continue
            # 匹配 from .xxx import ... / from xxx import ... / import xxx（仅当 xxx 是 py/ 下同级模块时剥离）
            m_from = re.match(r"^\s*from\s+\.?([A-Za-z_]\w*)\s+import\s+", line)
            m_imp = re.match(r"^\s*import\s+([A-Za-z_]\w*)(?:\s+as\s+\w+)?\s*$", line)
            mod = m_from.group(1) if m_from else (m_imp.group(1) if m_imp else None)
            if mod and mod in sibling_stems:
                continue
        else:
            # 剥离对 R/ 目录下同级 .R 文件的 source("...")
            m_src = re.match(r'^\s*source\s*\(\s*["\']([^"\']+)["\']\s*\)', line)
            if m_src and Path(m_src.group(1)).stem in sibling_stems:
                continue

        kept_lines.append(line)

    return "\n".join(kept_lines).strip(), future_lines


def build_config_block(lang: str, color_cfg: dict | None, geneset_cfg: dict | None) -> str:
    blocks: list[str] = []
    if lang == "py":
        if color_cfg is not None:
            blocks.append(
                "# Embedded color_maping.json\n"
                f"EMBEDDED_COLOR_MAPPING = {json.dumps(color_cfg, ensure_ascii=False, indent=2)}"
            )
        if geneset_cfg is not None:
            blocks.append(
                "# Embedded gene_sets.json\n"
                f"EMBEDDED_GENE_SETS = {json.dumps(geneset_cfg, ensure_ascii=False, indent=2)}"
            )
    else:
        if color_cfg is not None:
            raw = json.dumps(color_cfg, ensure_ascii=False)
            blocks.append(
                "# Embedded color_maping.json\n"
                f"EMBEDDED_COLOR_MAPPING_JSON <- r'({raw})'\n"
                "if (requireNamespace('jsonlite', quietly = TRUE)) {\n"
                "  EMBEDDED_COLOR_MAPPING <- jsonlite::fromJSON(EMBEDDED_COLOR_MAPPING_JSON, simplifyVector = TRUE)\n"
                "}"
            )
        if geneset_cfg is not None:
            raw = json.dumps(geneset_cfg, ensure_ascii=False)
            blocks.append(
                "# Embedded gene_sets.json\n"
                f"EMBEDDED_GENE_SETS_JSON <- r'({raw})'\n"
                "if (requireNamespace('jsonlite', quietly = TRUE)) {\n"
                "  EMBEDDED_GENE_SETS <- jsonlite::fromJSON(EMBEDDED_GENE_SETS_JSON, simplifyVector = TRUE)\n"
                "}"
            )
    return "\n\n".join(blocks)


def build_language_bundle(lang: str, color_cfg: dict | None, geneset_cfg: dict | None) -> str:
    files = collect_source_files(lang)
    sibling_stems = {p.stem for p in files}
    sep = "#" * 76

    all_futures: list[str] = []
    seen_funcs: dict[str, str] = {}
    toc_lines: list[str] = []
    sections: list[str] = []

    for f in files:
        raw_code = f.read_text(encoding="utf-8")
        cleaned, futures = clean_module_code(raw_code, lang, sibling_stems)
        for ft in futures:
            if ft not in all_futures:
                all_futures.append(ft)

        funcs = find_defined_functions(cleaned, lang)
        for fn in funcs:
            if fn in seen_funcs:
                print(f"[WARNING] [{lang}] 函数重名: '{fn}' 同时出现在 {seen_funcs[fn]} 和 {f.name}")
            else:
                seen_funcs[fn] = f.name

        fn_preview = ", ".join(funcs) if funcs else "(no top-level functions)"
        toc_lines.append(f"#   - {f.name}: {fn_preview}")
        sections.append(f"{sep}\n# SECTION: {lang}/{f.name}\n{sep}\n\n{cleaned}\n")

    header_parts: list[str] = []
    if all_futures:
        header_parts.append("\n".join(all_futures))

    header_parts.append(
        f"{sep}\n"
        f"# AUTO-GENERATED BY build_dist.py — DO NOT EDIT DIRECTLY\n"
        f"# Included modules ({len(files)}):\n"
        + "\n".join(toc_lines)
        + f"\n{sep}"
    )

    cfg_block = build_config_block(
        lang,
        color_cfg=color_cfg,
        geneset_cfg=geneset_cfg if EMBED_GENESETS_IN_ALL else None,
    )
    if cfg_block:
        header_parts.append(f"{sep}\n# SECTION: embedded_config\n{sep}\n\n{cfg_block}")

    return "\n\n".join(header_parts + sections).rstrip() + "\n"


def main() -> None:
    DIST_DIR.mkdir(parents=True, exist_ok=True)

    color_cfg = load_json_if_exists("color_maping.json", "color_mapping.json")
    geneset_cfg = load_json_if_exists("gene_sets.json")

    outputs: dict[str, str] = {
        "R_all_standalone.R": build_language_bundle("R", color_cfg, geneset_cfg),
        "py_all_standalone.py": build_language_bundle("py", color_cfg, geneset_cfg),
    }

    if not EMBED_GENESETS_IN_ALL and geneset_cfg is not None:
        outputs["R_genesets_standalone.R"] = build_config_block("R", None, geneset_cfg) + "\n"
        outputs["py_genesets_standalone.py"] = build_config_block("py", None, geneset_cfg) + "\n"

    if CLEAN_STALE_DIST:
        for old in DIST_DIR.iterdir():
            if old.is_file() and old.name not in outputs:
                old.unlink()
                print(f"[CLEAN] Removed stale file: {old.name}")

    for filename, content in outputs.items():
        out_path = DIST_DIR / filename
        out_path.write_text(content, encoding="utf-8")
        print(f"[BUILT] {out_path.relative_to(ROOT)} ({len(content.encode('utf-8')):,} bytes)")


if __name__ == "__main__":
    main()
