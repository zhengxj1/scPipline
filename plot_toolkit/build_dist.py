#!/usr/bin/env python3
"""
将 plot_toolkit 自动打包为三组对称的 R / Python 独立单文件（共 6 个）：
  1. 颜色与样式 : dist/R_style_standalone.R      | dist/py_style_standalone.py
  2. 基因集     : dist/R_genesets_standalone.R   | dist/py_genesets_standalone.py
  3. 其他函数   : dist/R_functions_standalone.R  | dist/py_functions_standalone.py

特性：
  - 仅锁定核心底座顺序，新增 .R / .py 模块自动按字母序并入 functions 包；
  - 自动跳过 <= 10 字节的空占位文件及下划线开头的内部文件；
  - 完整支持剥离单行/多行同级本地 import（含 alias 代理兼容）与 R 的同级 source；
  - 自动检测跨文件重名函数并打印警告，自动清理 dist/ 下过时产物。
"""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CONFIG_DIR = ROOT / "config"
DIST_DIR = ROOT / "dist"

CLEAN_STALE_DIST = True

# 归入“颜色与样式”包的文件（不会重复打进 functions 包）
STYLE_FILES = {
    "R": ["project_style.R"],
    "py": ["project_style.py"],
}

# “其他函数”包中需要置顶的底座顺序；其余新文件自动按字母序追加
FUNCTION_PINNED_ORDER = {
    "R": [
        "base.R",
        "io_and_preprocess.R",
    ],
    "py": [
        "plot_primitives.py",
        "adata_utils.py",
        "base.py",
    ],
}

SEP = "#" * 76


def load_json_if_exists(*candidates: str) -> dict | None:
    for name in candidates:
        p = CONFIG_DIR / name
        if p.exists() and p.stat().st_size > 2:
            return json.loads(p.read_text(encoding="utf-8"))
    return None


def all_sibling_stems(lang: str) -> set[str]:
    """收集该语言目录下全部源码文件名（含 style 和 functions），用于剥离内部互相引用。"""
    ext = ".R" if lang == "R" else ".py"
    folder = ROOT / lang
    if not folder.exists():
        return set()
    return {p.stem for p in folder.glob(f"*{ext}")}


def collect_style_files(lang: str) -> list[Path]:
    folder = ROOT / lang
    return [
        folder / name
        for name in STYLE_FILES.get(lang, [])
        if (folder / name).is_file() and (folder / name).stat().st_size > 10
    ]


def collect_function_files(lang: str) -> list[Path]:
    ext = ".R" if lang == "R" else ".py"
    folder = ROOT / lang
    if not folder.exists():
        return []

    style_set = {(folder / name).resolve() for name in STYLE_FILES.get(lang, [])}
    pinned = [
        folder / name
        for name in FUNCTION_PINNED_ORDER.get(lang, [])
        if (folder / name).is_file() and (folder / name).resolve() not in style_set
    ]
    pinned_set = {p.resolve() for p in pinned}

    others = sorted(
        p
        for p in folder.glob(f"*{ext}")
        if p.resolve() not in style_set
        and p.resolve() not in pinned_set
        and not p.name.startswith("_")
    )
    return [p for p in (pinned + others) if p.stat().st_size > 10]


def find_defined_functions(code: str, lang: str) -> list[str]:
    if lang == "py":
        return re.findall(r"^def\s+([A-Za-z_]\w*)\s*\(", code, flags=re.MULTILINE)
    return re.findall(r"^([A-Za-z_.][\w.]*)\s*(?:<-|=)\s*function\s*\(", code, flags=re.MULTILINE)


def _strip_py_comment(line: str) -> str:
    return line.split("#", 1)[0]


def clean_module_code(
    code: str, lang: str, sibling_stems: set[str]
) -> tuple[str, list[str], list[str]]:
    """
    剥离同级模块引用，返回 (清洗后代码, __future__ 列表, 需要代理的模块别名列表)。
    支持多行 `from xxx import (\n ...\n)` 剥离。
    """
    future_lines: list[str] = []
    aliases: list[str] = []
    kept_lines: list[str] = []

    skipping_multiline = False
    paren_balance = 0

    for line in code.splitlines():
        if lang == "py":
            if skipping_multiline:
                no_cmt = _strip_py_comment(line)
                paren_balance += no_cmt.count("(") - no_cmt.count(")")
                if paren_balance <= 0:
                    skipping_multiline = False
                    paren_balance = 0
                continue

            if re.match(r"^\s*from\s+__future__\s+import\s+", line):
                future_lines.append(line.strip())
                continue

            # 1) from . import project_style [as ps]
            m_rel = re.match(
                r"^\s*from\s+\.\s+import\s+([A-Za-z_]\w*)(?:\s+as\s+([A-Za-z_]\w*))?\s*(?:#.*)?$",
                line,
            )
            if m_rel and m_rel.group(1) in sibling_stems:
                alias = m_rel.group(2) or m_rel.group(1)
                if alias not in aliases:
                    aliases.append(alias)
                continue

            # 2) from [.]project_style import ...（支持跨行括号）
            m_from = re.match(r"^\s*from\s+\.?([A-Za-z_]\w*)\s+import\s+", line)
            if m_from and m_from.group(1) in sibling_stems:
                no_cmt = _strip_py_comment(line)
                bal = no_cmt.count("(") - no_cmt.count(")")
                if bal > 0:
                    skipping_multiline = True
                    paren_balance = bal
                continue

            # 3) import project_style [as ps]
            m_imp = re.match(
                r"^\s*import\s+([A-Za-z_]\w*)(?:\s+as\s+([A-Za-z_]\w*))?\s*(?:#.*)?$",
                line,
            )
            if m_imp and m_imp.group(1) in sibling_stems:
                alias = m_imp.group(2) or m_imp.group(1)
                if alias not in aliases:
                    aliases.append(alias)
                continue
        else:
            m_src = re.match(r'^\s*source\s*\(\s*["\']([^"\']+)["\']\s*\)', line)
            if m_src and Path(m_src.group(1)).stem in sibling_stems:
                continue

        kept_lines.append(line)

    return "\n".join(kept_lines).strip(), future_lines, aliases


def _r_raw_json(payload: dict) -> str:
    """用自定义分隔符的 R raw string 包裹 JSON，防止文本中出现 )' 导致截断。"""
    raw = json.dumps(payload, ensure_ascii=False)
    delim = "---"
    while f"){delim}\"" in raw:
        delim += "-"
    return f'r"{delim}({raw}){delim}"'


def build_color_config_block(lang: str, color_cfg: dict | None) -> str:
    if color_cfg is None:
        return ""
    if lang == "py":
        return (
            "# Embedded color_maping.json\n"
            f"EMBEDDED_COLOR_MAPPING = {json.dumps(color_cfg, ensure_ascii=False, indent=2)}"
        )
    return (
        "# Embedded color_maping.json\n"
        f"EMBEDDED_COLOR_MAPPING_JSON <- {_r_raw_json(color_cfg)}\n"
        "if (requireNamespace('jsonlite', quietly = TRUE)) {\n"
        "  EMBEDDED_COLOR_MAPPING <- jsonlite::fromJSON(EMBEDDED_COLOR_MAPPING_JSON, simplifyVector = TRUE)\n"
        "}"
    )


def build_genesets_bundle(lang: str, geneset_cfg: dict) -> str:
    if lang == "py":
        data_literal = json.dumps(geneset_cfg, ensure_ascii=False, indent=2)
        return (
            f"{SEP}\n"
            "# AUTO-GENERATED BY build_dist.py — DO NOT EDIT DIRECTLY\n"
            "# Standalone Gene Sets (Python)\n"
            f"{SEP}\n\n"
            f"GENE_SETS = {data_literal}\n"
            "EMBEDDED_GENE_SETS = GENE_SETS\n\n"
            "def list_gene_sets() -> list[str]:\n"
            "    \"\"\"返回顶层基因集类别名。\"\"\"\n"
            "    return list(GENE_SETS.keys())\n\n"
            "def get_gene_set(name: str, subkey: str | None = None):\n"
            "    \"\"\"按名称获取基因列表；若为嵌套字典，可再传 subkey。\"\"\"\n"
            "    val = GENE_SETS[name]\n"
            "    return val[subkey] if (subkey is not None and isinstance(val, dict)) else val\n"
        )

    return (
        f"{SEP}\n"
        "# AUTO-GENERATED BY build_dist.py — DO NOT EDIT DIRECTLY\n"
        "# Standalone Gene Sets (R)\n"
        f"{SEP}\n\n"
        "if (!requireNamespace('jsonlite', quietly = TRUE)) {\n"
        "  stop(\"请先安装 jsonlite: install.packages('jsonlite')\")\n"
        "}\n"
        f"EMBEDDED_GENE_SETS_JSON <- {_r_raw_json(geneset_cfg)}\n"
        "GENE_SETS <- jsonlite::fromJSON(EMBEDDED_GENE_SETS_JSON, simplifyVector = TRUE)\n"
        "EMBEDDED_GENE_SETS <- GENE_SETS\n\n"
        "list_gene_sets <- function() {\n"
        "  names(GENE_SETS)\n"
        "}\n\n"
        "get_gene_set <- function(name, subkey = NULL) {\n"
        "  val <- GENE_SETS[[name]]\n"
        "  if (is.null(val)) stop(sprintf(\"未找到基因集: '%s'\", name))\n"
        "  if (!is.null(subkey)) {\n"
        "    val <- val[[subkey]]\n"
        "    if (is.null(val)) stop(sprintf(\"在 '%s' 中未找到子基因集: '%s'\", name, subkey))\n"
        "  }\n"
        "  val\n"
        "}\n"
    )


def _assemble_modules(
    lang: str,
    files: list[Path],
    sibling_stems: set[str],
    bundle_title: str,
    seen_funcs: dict[str, str],
    extra_top_block: str = "",
    dependency_notice: str = "",
) -> str:
    all_futures: list[str] = []
    all_aliases: list[str] = []
    toc_lines: list[str] = []
    sections: list[str] = []

    for f in files:
        raw_code = f.read_text(encoding="utf-8")
        cleaned, futures, aliases = clean_module_code(raw_code, lang, sibling_stems)
        for ft in futures:
            if ft not in all_futures:
                all_futures.append(ft)
        for al in aliases:
            if al not in all_aliases:
                all_aliases.append(al)

        funcs = find_defined_functions(cleaned, lang)
        for fn in funcs:
            if fn in seen_funcs:
                print(f"[WARNING] [{lang}] 函数重名: '{fn}' 同时出现在 {seen_funcs[fn]} 和 {f.name}")
            else:
                seen_funcs[fn] = f.name

        fn_preview = ", ".join(funcs) if funcs else "(no top-level functions)"
        toc_lines.append(f"#   - {f.name}: {fn_preview}")
        sections.append(f"{SEP}\n# SECTION: {lang}/{f.name}\n{SEP}\n\n{cleaned}\n")

    header_parts: list[str] = []
    if all_futures:
        header_parts.append("\n".join(all_futures))

    toc_text = "\n".join(toc_lines) if toc_lines else "#   (none)"
    header_parts.append(
        f"{SEP}\n"
        f"# AUTO-GENERATED BY build_dist.py — DO NOT EDIT DIRECTLY\n"
        f"# Bundle: {bundle_title} ({len(files)} modules)\n"
        f"# Included modules:\n"
        f"{toc_text}\n"
        f"{SEP}"
    )

    if dependency_notice:
        header_parts.append(dependency_notice.strip())

    if lang == "py" and all_aliases:
        proxy_lines = [
            "# 兼容同级模块别名访问（如 import project_style as ps）",
            "class _ToolkitGlobalProxy:",
            "    def __getattr__(self, name):",
            "        g = globals()",
            "        if name in g:",
            "            return g[name]",
            "        raise AttributeError(f\"全局环境中未找到 '{name}'，请确认已先加载 py_style_standalone.py\")",
            "",
            *[f"{al} = _ToolkitGlobalProxy()" for al in all_aliases],
        ]
        header_parts.append("\n".join(proxy_lines))

    if extra_top_block:
        header_parts.append(f"{SEP}\n# SECTION: embedded_config\n{SEP}\n\n{extra_top_block}")

    return "\n\n".join(header_parts + sections).rstrip() + "\n"


def build_for_language(lang: str, color_cfg: dict | None, geneset_cfg: dict | None) -> dict[str, str]:
    sibling_stems = all_sibling_stems(lang)
    seen_funcs: dict[str, str] = {}
    ext = ".R" if lang == "R" else ".py"
    prefix = "R" if lang == "R" else "py"

    outputs: dict[str, str] = {}

    # 1) 颜色与样式
    style_files = collect_style_files(lang)
    outputs[f"{prefix}_style_standalone{ext}"] = _assemble_modules(
        lang=lang,
        files=style_files,
        sibling_stems=sibling_stems,
        bundle_title=f"{prefix}_style (colors + publication style)",
        seen_funcs=seen_funcs,
        extra_top_block=build_color_config_block(lang, color_cfg),
    )

    # 2) 基因集
    if geneset_cfg is not None:
        outputs[f"{prefix}_genesets_standalone{ext}"] = build_genesets_bundle(lang, geneset_cfg)

    # 3) 其他全部函数
    func_files = collect_function_files(lang)
    if lang == "py":
        notice = (
            "if 'color_maping' not in globals() or 'resolve_palette' not in globals():\n"
            "    print('[plot_toolkit] 提示：尚未加载 py_style_standalone.py，涉及配色或画图规范的函数请先运行它。')"
        )
    else:
        notice = (
            "if (!exists('color_maping', inherits = TRUE) || !exists('resolve_palette', inherits = TRUE)) {\n"
            "  message('[plot_toolkit] 提示：尚未加载 R_style_standalone.R，涉及配色或画图规范的函数请先加载它。')\n"
            "}"
        )

    outputs[f"{prefix}_functions_standalone{ext}"] = _assemble_modules(
        lang=lang,
        files=func_files,
        sibling_stems=sibling_stems,
        bundle_title=f"{prefix}_functions (all analysis & plotting functions)",
        seen_funcs=seen_funcs,
        dependency_notice=notice,
    )

    return outputs


def main() -> None:
    DIST_DIR.mkdir(parents=True, exist_ok=True)

    color_cfg = load_json_if_exists("color_maping.json", "color_mapping.json")
    geneset_cfg = load_json_if_exists("gene_sets.json")

    outputs: dict[str, str] = {}
    outputs.update(build_for_language("R", color_cfg, geneset_cfg))
    outputs.update(build_for_language("py", color_cfg, geneset_cfg))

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
