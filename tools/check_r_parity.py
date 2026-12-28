#!/usr/bin/env python3
"""Permanent mechanical parity, wrapper-sync, safety, and OSS-hygiene gate for `r-statoxide`.

Stdlib-only Python 3.11+ gate designed to run both:
  1. In single-repo CI (`python3 tools/check_r_parity.py --verify --no-so-dev`),
     where companion `so-dev` is absent.
  2. Locally or in dual-repo development (`python3 tools/check_r_parity.py --verify --so-dev ../so-dev`,
     or auto-detecting sibling `../so-dev` when present), enforcing a strict shrinking
     parity ratchet against `tools/parity_ratchet.json`.

Checks enforced unconditionally:
  - `savvy-wrappers-sync`   : `#[savvy]` Rust exports (`src/rust/src/**/*.rs`) <->
                              `R/000-wrappers.R` <-> `src/init.c` exact parity &
                              zero orphaned `rs_*` / `Handle$assoc` wrappers.
  - `namespace-consistency` : `NAMESPACE` exports & S3methods <-> `R/*.R` definitions,
                              `R/namespace.R` `so$<domain>` targets (0 broken targets),
                              and `DESCRIPTION` <-> `src/rust/Cargo.toml` version parity.
  - `rust-safety`           : Zero unauthorized `unsafe`, `.unwrap()`, `.expect()`,
                              `panic!()`, `todo!()`, `unimplemented!()`, `dbg!()`, or
                              bare `#[allow(...)]` without `reason = "..."` in non-test
                              Rust library code, plus strict `Cargo.toml` lint lock.
  - `oss-hygiene`           : Zero personal home paths, personal emails, RFC1918 IPs,
                              secrets, `.env` files, or broken relative markdown links,
                              plus schema/sorting validation of `tools/parity_ratchet.json`.

Cross-repo check (when `so-dev` is provided or auto-detected):
  - `cross-repo-ratchet`    : Reuses `<so-dev>/tools/rust_surface_parity.py` to enforce
                              a strict bidirectional shrinking ratchet over:
                                * `tracked_tier_a_gaps`
                                * `tracked_enum_variant_gaps`
                                * `tracked_bayes_dsl_gaps`
                                * `tracked_infer_gaps`
                              Hard-fails on ANY new gap OR any stale resolved entry not
                              yet removed from `tools/parity_ratchet.json`.

All emitted paths are strictly relative and OSS-clean.
"""

from __future__ import annotations

import argparse
import dataclasses
import importlib.util
import json
import os
import re
import subprocess
import sys
import time
import tomllib
from pathlib import Path
from typing import Any

R_REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RATCHET_PATH = R_REPO_ROOT / "tools" / "parity_ratchet.json"

# Sole permitted unsafe FFI boundary if Arrow C Data Interface unsafe is ever added.
ALLOWED_UNSAFE_FILES: frozenset[str] = frozenset({"src/rust/src/arrow_bridge.rs"})

REQUIRED_RUST_LINTS: tuple[str, ...] = (
    "unreachable_pub",
    "unused_crate_dependencies",
    "unsafe_op_in_unsafe_fn",
)

REQUIRED_CLIPPY_LINTS: tuple[str, ...] = (
    "expect_used",
    "unwrap_used",
    "print_stdout",
    "print_stderr",
    "unused_self",
    "allow_attributes_without_reason",
    "panic",
    "panic_in_result_fn",
    "todo",
    "unimplemented",
)

RE_CFG_TEST = re.compile(r"#\s*\[\s*cfg\s*\([^]]*\btest\b[^]]*\)\s*\]")
RE_UNSAFE_USE = re.compile(
    r"\bunsafe\s*\{|\bunsafe\s+fn\b|\bunsafe\s+impl\b|\bunsafe\s+trait\b|#!?\[\s*unsafe\s*\("
)
RE_ALLOW_UNSAFE = re.compile(r"#!?\[allow\([^)]*unsafe_code[^)]*\)\]")
RE_ALLOW_ATTR_START = re.compile(r"#!?\[allow\(")
RE_ALLOW_REASON = re.compile(r"\breason\s*=")

RUST_FORBIDDEN_PROD: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("unwrap", re.compile(r"\.unwrap\s*\(")),
    ("expect", re.compile(r"\.expect\s*\(")),
    ("panic", re.compile(r"\bpanic!\s*\(")),
    ("todo", re.compile(r"\b(?:todo|unimplemented)!\s*\(")),
    ("dbg", re.compile(r"\bdbg!\s*\(")),
)

HYGIENE_FORBIDDEN: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("unix-home-path", re.compile(r"/(?:home|Users)/[A-Za-z0-9._-]+/", re.IGNORECASE)),
    (
        "windows-user-path",
        re.compile(r"[A-Za-z]:[/\\]Users[/\\][A-Za-z0-9._-]+[/\\]", re.IGNORECASE),
    ),
    ("local-mount-path", re.compile(r"/mnt/[A-Za-z0-9._-]+/")),
    (
        "personal-email",
        re.compile(
            r"\b[A-Za-z0-9._%+-]+@(?:163|126|qq|gmail|outlook|hotmail|icloud)\.com\b",
            re.IGNORECASE,
        ),
    ),
    (
        "private-rfc1918-ip",
        re.compile(
            r"(?:(?<=@)|(?<=//)|(?<=\")|(?<='))\b"
            r"(?:192\.168\.\d{1,3}\.\d{1,3}"
            r"|10\.\d{1,3}\.\d{1,3}\.\d{1,3}"
            r"|172\.(?:1[6-9]|2\d|3[01])\.\d{1,3}\.\d{1,3})\b"
        ),
    ),
    (
        "regional-mirror-url",
        re.compile(
            r"mirrors\.(?:aliyun\.com|tuna\.tsinghua\.edu\.cn|ustc\.edu\.cn)",
            re.IGNORECASE,
        ),
    ),
)

SECRET_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("private-key", re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----")),
    ("github-pat", re.compile(r"\bgh[pousr]_[A-Za-z0-9]{36,}\b")),
    ("openai-key", re.compile(r"\bsk-(?:proj-)?[A-Za-z0-9]{20,}\b")),
    ("aws-key", re.compile(r"\bAKIA[0-9A-Z]{16}\b")),
)

FORBIDDEN_TRACKED_PATHS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("tracked-dotenv", re.compile(r"(?:^|/)\.env(?:\..+)?$")),
    ("local-cargo-override", re.compile(r"(?:^|/)config\.local\.toml$")),
)

RE_FENCED_CODE = re.compile(r"```.*?```|~~~.*?~~~", re.DOTALL)
RE_INLINE_CODE = re.compile(r"`[^`\n]+`")
RE_MD_LINK = re.compile(r'(?:\]\(|href=")([^)"#]+)')

BINARY_EXTS: frozenset[str] = frozenset(
    {
        ".png",
        ".jpg",
        ".jpeg",
        ".gif",
        ".ico",
        ".parquet",
        ".so",
        ".dylib",
        ".dll",
        ".a",
        ".o",
        ".pyd",
        ".gz",
        ".xz",
        ".zip",
        ".whl",
        ".bin",
    }
)


@dataclasses.dataclass
class CheckResult:
    name: str
    status: str  # "PASS", "FAIL", or "SKIP"
    duration_s: float
    summary: str
    findings: list[str] = dataclasses.field(default_factory=list)

    @property
    def passed(self) -> bool:
        return self.status in ("PASS", "SKIP")

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "status": self.status,
            "duration_s": round(self.duration_s, 4),
            "summary": self.summary,
            "findings": self.findings,
        }


# ---------------------------------------------------------------------------
# Self-contained Rust lexical helpers
# ---------------------------------------------------------------------------


def strip_rust_comments_and_strings(src: str, *, preserve_strings: bool = False) -> str:
    """Strip Rust `//`, nested `/* ... */`, and string/char literals while preserving newlines."""
    out: list[str] = []
    n = len(src)
    i = 0
    while i < n:
        c = src[i]
        if c == "/" and i + 1 < n and src[i + 1] == "/":
            i += 2
            while i < n and src[i] != "\n":
                i += 1
            continue
        if c == "/" and i + 1 < n and src[i + 1] == "*":
            depth = 1
            i += 2
            while i < n and depth > 0:
                if src[i] == "/" and i + 1 < n and src[i + 1] == "*":
                    depth += 1
                    i += 2
                elif src[i] == "*" and i + 1 < n and src[i + 1] == "/":
                    depth -= 1
                    i += 2
                else:
                    if src[i] == "\n":
                        out.append("\n")
                    i += 1
            continue
        if (c == "r" or (c == "b" and i + 1 < n and src[i + 1] == "r")) and (
            i == 0 or not (src[i - 1].isalnum() or src[i - 1] == "_")
        ):
            j = i + (2 if c == "b" else 1)
            hashes = 0
            while j < n and src[j] == "#":
                hashes += 1
                j += 1
            if j < n and src[j] == '"':
                start = i
                j += 1
                end_seq = '"' + "#" * hashes
                end_idx = src.find(end_seq, j)
                end_idx = n if end_idx == -1 else end_idx + len(end_seq)
                chunk = src[start:end_idx]
                out.append(chunk if preserve_strings else '"' + "\n" * chunk.count("\n") + '"')
                i = end_idx
                continue
        if c == '"' or (
            c == "b"
            and i + 1 < n
            and src[i + 1] == '"'
            and (i == 0 or not (src[i - 1].isalnum() or src[i - 1] == "_"))
        ):
            start = i
            i += 2 if c == "b" else 1
            while i < n:
                if src[i] == "\\":
                    i += 2
                elif src[i] == '"':
                    i += 1
                    break
                else:
                    i += 1
            chunk = src[start:i]
            out.append(chunk if preserve_strings else '"' + "\n" * chunk.count("\n") + '"')
            continue
        if c == "'":
            if i + 1 < n and src[i + 1] == "\\":
                j = i + 2
                while j < n and src[j] != "'" and src[j] != "\n":
                    j += 1
                if j < n and src[j] == "'":
                    out.append("' '")
                    i = j + 1
                    continue
            elif i + 2 < n and src[i + 2] == "'" and src[i + 1] != "\n":
                out.append("' '")
                i += 3
                continue
        out.append(c)
        i += 1
    return "".join(out)


def split_non_test_and_test(src: str) -> tuple[str, str]:
    """Split Rust source into `(non_test_code, test_code)` via `#[cfg(...test...)]`."""
    n = len(src)
    non_test: list[str] = []
    test_parts: list[str] = []
    i = 0

    while i < n:
        match = RE_CFG_TEST.search(src, i)
        if not match:
            non_test.append(src[i:])
            break
        start = match.start()
        if "not(test)" in match.group(0):
            non_test.append(src[i : match.end()])
            i = match.end()
            continue
        non_test.append(src[i:start])
        j = match.end()
        while j < n:
            while j < n and src[j].isspace():
                j += 1
            if j < n and src[j] == "#" and j + 1 < n and src[j + 1] == "[":
                bdepth = 0
                while j < n:
                    if src[j] == "[":
                        bdepth += 1
                    elif src[j] == "]":
                        bdepth -= 1
                        if bdepth == 0:
                            j += 1
                            break
                    j += 1
                continue
            break
        brace_depth = 0
        saw_brace = False
        while j < n:
            ch = src[j]
            if ch == "{":
                brace_depth += 1
                saw_brace = True
            elif ch == "}":
                brace_depth -= 1
                if saw_brace and brace_depth == 0:
                    j += 1
                    break
            elif ch == ";" and not saw_brace:
                j += 1
                break
            j += 1
        chunk = src[start:j]
        test_parts.append(chunk)
        non_test.append("\n" * chunk.count("\n"))
        i = j

    return "".join(non_test), "\n".join(test_parts)


def find_matching_brace(src: str, open_idx: int) -> int:
    depth = 0
    for i in range(open_idx, len(src)):
        if src[i] == "{":
            depth += 1
        elif src[i] == "}":
            depth -= 1
            if depth == 0:
                return i
    return len(src) - 1


def extract_balanced_bracket(text: str, start_idx: int) -> str:
    open_idx = text.find("[", start_idx)
    if open_idx == -1:
        return text[start_idx:]
    depth = 0
    in_str = False
    escaped = False
    for idx in range(open_idx, len(text)):
        ch = text[idx]
        if in_str:
            if escaped:
                escaped = False
            elif ch == "\\":
                escaped = True
            elif ch == '"':
                in_str = False
            continue
        if ch == '"':
            in_str = True
        elif ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
            if depth == 0:
                return text[start_idx : idx + 1]
    return text[start_idx:]


def strip_rust_attrs(header: str) -> str:
    res: list[str] = []
    k = 0
    length = len(header)
    while k < length:
        if header[k] == "#" and (
            (k + 1 < length and header[k + 1] == "[")
            or (k + 2 < length and header[k + 1] == "!" and header[k + 2] == "[")
        ):
            bdepth = 0
            while k < length:
                if header[k] == "[":
                    bdepth += 1
                elif header[k] == "]":
                    bdepth -= 1
                    if bdepth == 0:
                        k += 1
                        break
                k += 1
        else:
            res.append(header[k])
            k += 1
    return "".join(res).strip()


def run_cmd(cmd: list[str], *, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=str(cwd), text=True, capture_output=True, check=False)


# ---------------------------------------------------------------------------
# Check 1: #[savvy] Rust <-> R/000-wrappers.R <-> src/init.c consistency
# ---------------------------------------------------------------------------


def parse_savvy_rust_exports(rust_src_dir: Path) -> dict[str, Any]:
    fns: set[str] = set()
    structs: set[str] = set()
    assoc_fns: dict[str, set[str]] = {}
    methods: dict[str, set[str]] = {}

    for path in sorted(rust_src_dir.rglob("*.rs")):
        stripped = strip_rust_comments_and_strings(path.read_text(encoding="utf-8"))
        non_test, _ = split_non_test_and_test(stripped)
        n = len(non_test)
        i = 0
        cur_start = 0
        while i < n:
            ch = non_test[i]
            if ch == "{":
                hdr = non_test[cur_start:i]
                end_b = find_matching_brace(non_test, i)
                body = non_test[i + 1 : end_b]
                i = end_b + 1
                cur_start = i
                if "#[savvy]" not in hdr:
                    continue
                clean = strip_rust_attrs(hdr)
                if m := re.match(r"^(?:pub(?:\([^)]*\))?\s+)?fn\s+([A-Za-z0-9_]+)\b", clean):
                    fns.add(m.group(1))
                elif m := re.match(r"^(?:pub(?:\([^)]*\))?\s+)?struct\s+([A-Za-z0-9_]+)\b", clean):
                    sname = m.group(1)
                    structs.add(sname)
                    assoc_fns.setdefault(sname, set())
                    methods.setdefault(sname, set())
                elif m := re.match(r"^impl\s+([A-Za-z0-9_]+)\b", clean):
                    sname = m.group(1)
                    assoc_fns.setdefault(sname, set())
                    methods.setdefault(sname, set())
                    idx = 0
                    seg_start = 0
                    segs: list[str] = []
                    while idx < len(body):
                        if body[idx] == "{":
                            segs.append(body[seg_start:idx])
                            idx = find_matching_brace(body, idx) + 1
                            seg_start = idx
                        elif body[idx] == ";":
                            segs.append(body[seg_start:idx])
                            idx += 1
                            seg_start = idx
                        else:
                            idx += 1
                    for raw_seg in segs:
                        seg = strip_rust_attrs(raw_seg)
                        mm = re.match(
                            r"^(?:pub(?:\([^)]*\))?\s+)?(?:(?:const|async|unsafe)\s+)*"
                            r"fn\s+([A-Za-z0-9_]+)\s*(?:<[^>]*>)?\s*\((.*)",
                            seg,
                            re.DOTALL,
                        )
                        if not mm:
                            continue
                        mname = mm.group(1)
                        has_self = bool(
                            re.match(
                                r"^\s*(?:&(?:'[a-zA-Z_][a-zA-Z0-9_]*\s+)?(?:mut\s+)?|mut\s+)?self\b",
                                mm.group(2),
                            )
                        )
                        if has_self:
                            methods[sname].add(mname)
                        else:
                            assoc_fns[sname].add(mname)
            elif ch == ";":
                hdr = non_test[cur_start:i]
                i += 1
                cur_start = i
                if "#[savvy]" in hdr:
                    clean = strip_rust_attrs(hdr)
                    if m := re.match(
                        r"^(?:pub(?:\([^)]*\))?\s+)?struct\s+([A-Za-z0-9_]+)\b", clean
                    ):
                        sname = m.group(1)
                        structs.add(sname)
                        assoc_fns.setdefault(sname, set())
                        methods.setdefault(sname, set())
            else:
                i += 1

    return {
        "fns": fns,
        "structs": structs,
        "assoc_fns": assoc_fns,
        "methods": methods,
    }


def check_savvy_wrappers_sync(r_root: Path) -> CheckResult:
    t0 = time.monotonic()
    findings: list[str] = []

    rust_src_dir = r_root / "src" / "rust" / "src"
    wrappers_r = r_root / "R" / "000-wrappers.R"
    init_c = r_root / "src" / "init.c"

    for required in (rust_src_dir, wrappers_r, init_c):
        if not required.exists():
            rel = required.relative_to(r_root).as_posix()
            findings.append(f"required path missing: {rel}")
    if findings:
        return CheckResult(
            "savvy-wrappers-sync",
            "FAIL",
            time.monotonic() - t0,
            f"{len(findings)} missing required source/wrapper file(s)",
            findings,
        )

    rs = parse_savvy_rust_exports(rust_src_dir)
    w_txt = wrappers_r.read_text(encoding="utf-8")
    init_txt = init_c.read_text(encoding="utf-8")

    w_fns = set(
        re.findall(
            r"^`([A-Za-z0-9_]+)`\s*<-\s*function\([^)]*\)\s*\{\s*\n"
            r"(?:\s*`[A-Za-z0-9_]+`\s*<-\s*\.savvy_extract_ptr\([^\n]+\n)*"
            r"\s*(?:\.savvy_wrap_[A-Za-z0-9_]+\()?\s*\.Call\(savvy_\1__impl",
            w_txt,
            re.MULTILINE,
        )
    )
    w_structs = set(
        re.findall(
            r"^`([A-Za-z0-9_]+)`\s*<-\s*new\.env\(parent\s*=\s*emptyenv\(\)\)",
            w_txt,
            re.MULTILINE,
        )
    )
    w_assoc: dict[str, set[str]] = {s: set() for s in w_structs}
    for m in re.finditer(r"^`([A-Za-z0-9_]+)`\$`([A-Za-z0-9_]+)`\s*<-\s*function", w_txt, re.M):
        w_assoc.setdefault(m.group(1), set()).add(m.group(2))
    w_methods: dict[str, set[str]] = {}
    for s in w_structs:
        w_methods[s] = set(
            re.findall(
                rf"^`{re.escape(s)}_([A-Za-z0-9_]+)`\s*<-\s*function\(self\)",
                w_txt,
                re.MULTILINE,
            )
        )

    for fn in sorted(rs["fns"] - w_fns):
        findings.append(f"#[savvy] fn `{fn}` missing from R/000-wrappers.R (run savvy-cli update .)")
    for fn in sorted(w_fns - rs["fns"]):
        findings.append(f"orphaned wrapper fn `{fn}` in R/000-wrappers.R not found in Rust #[savvy]")

    for s in sorted(rs["structs"] - w_structs):
        findings.append(f"#[savvy] struct `{s}` missing from R/000-wrappers.R")
    for s in sorted(w_structs - rs["structs"]):
        findings.append(f"orphaned wrapper struct `{s}` in R/000-wrappers.R not in Rust #[savvy]")

    for s in sorted(rs["structs"] | w_structs):
        for af in sorted(rs["assoc_fns"].get(s, set()) - w_assoc.get(s, set())):
            findings.append(f"#[savvy] associated fn `{s}::{af}` missing from R/000-wrappers.R")
        for af in sorted(w_assoc.get(s, set()) - rs["assoc_fns"].get(s, set())):
            findings.append(f"orphaned associated fn `{s}${af}` in R/000-wrappers.R")
        for meth in sorted(rs["methods"].get(s, set()) - w_methods.get(s, set())):
            findings.append(f"#[savvy] method `{s}::{meth}` missing from R/000-wrappers.R")
        for meth in sorted(w_methods.get(s, set()) - rs["methods"].get(s, set())):
            findings.append(f"orphaned method `{s}_{meth}` in R/000-wrappers.R")

    # Verify R/000-wrappers.R .Call symbols <-> src/init.c registrations.
    w_calls = set(re.findall(r"\.Call\((savvy_[A-Za-z0-9_]+__impl)\b", w_txt))
    init_syms = set(re.findall(r'"(savvy_[A-Za-z0-9_]+__impl)"', init_txt))
    for sym in sorted(w_calls - init_syms):
        findings.append(f"R/000-wrappers.R calls `{sym}` missing from src/init.c")
    for sym in sorted(init_syms - w_calls):
        findings.append(f"orphaned registration `{sym}` in src/init.c unused by R/000-wrappers.R")

    # Verify every top-level wrapper fn & Handle$assoc constructor is consumed in R/*.R or tests/.
    r_code = "\n".join(
        p.read_text(encoding="utf-8")
        for p in sorted((r_root / "R").glob("*.R"))
        if p.name != "000-wrappers.R"
    )
    test_dir = r_root / "tests"
    test_code = (
        "\n".join(p.read_text(encoding="utf-8") for p in sorted(test_dir.rglob("*.R")))
        if test_dir.is_dir()
        else ""
    )
    r_and_tests = r_code + "\n" + test_code

    for fn in sorted(w_fns):
        if not re.search(rf"\b{re.escape(fn)}\b", r_and_tests):
            findings.append(f"orphaned wrapper fn `{fn}` never referenced in R/*.R or tests/")
    for s in sorted(w_structs):
        for af in sorted(w_assoc.get(s, set())):
            if f"{s}${af}" not in r_and_tests and f"{s}$`{af}`" not in r_and_tests:
                findings.append(
                    f"orphaned handle constructor `{s}${af}` never referenced in R/*.R or tests/"
                )

    total_assoc = sum(len(v) for v in w_assoc.values())
    total_methods = sum(len(v) for v in w_methods.values())
    summary = (
        f"0 drift / 0 orphaned across {len(w_fns)} fns, {len(w_structs)} structs, "
        f"{total_assoc} assoc fns, {total_methods} methods ({len(w_calls)} C symbols)"
        if not findings
        else f"{len(findings)} savvy wrapper/init.c sync issue(s)"
    )
    return CheckResult(
        "savvy-wrappers-sync",
        "PASS" if not findings else "FAIL",
        time.monotonic() - t0,
        summary,
        findings,
    )


# ---------------------------------------------------------------------------
# Check 2: NAMESPACE <-> R/*.R <-> R/namespace.R & Version parity
# ---------------------------------------------------------------------------


def _strip_r_comments(text: str) -> str:
    """Strip `#` line comments outside quotes so regexes ignore commented-out code."""
    out_lines: list[str] = []
    for line in text.splitlines():
        in_single = False
        in_double = False
        escaped = False
        cut = len(line)
        for idx, ch in enumerate(line):
            if escaped:
                escaped = False
                continue
            if ch == "\\" and (in_single or in_double):
                escaped = True
                continue
            if ch == "'" and not in_double:
                in_single = not in_single
            elif ch == '"' and not in_single:
                in_double = not in_double
            elif ch == "#" and not in_single and not in_double:
                cut = idx
                break
        out_lines.append(line[:cut])
    return "\n".join(out_lines)


def check_namespace_consistency(r_root: Path) -> CheckResult:
    t0 = time.monotonic()
    findings: list[str] = []

    ns_file = r_root / "NAMESPACE"
    ns_r_file = r_root / "R" / "namespace.R"
    desc_file = r_root / "DESCRIPTION"
    cargo_file = r_root / "src" / "rust" / "Cargo.toml"

    for p in (ns_file, ns_r_file, desc_file, cargo_file):
        if not p.is_file():
            findings.append(f"required file missing: {p.relative_to(r_root).as_posix()}")
    if findings:
        return CheckResult(
            "namespace-consistency",
            "FAIL",
            time.monotonic() - t0,
            f"{len(findings)} missing package metadata file(s)",
            findings,
        )

    # 1. Collect all top-level definitions in R/*.R.
    r_defs: set[str] = set()
    for path in sorted((r_root / "R").glob("*.R")):
        txt = _strip_r_comments(path.read_text(encoding="utf-8"))
        for m in re.finditer(r"^(?:`([^`]+)`|([A-Za-z0-9_.]+))\s*<-", txt, re.MULTILINE):
            r_defs.add(m.group(1) or m.group(2))

    # 2. Validate NAMESPACE exports & S3methods.
    ns_txt = ns_file.read_text(encoding="utf-8")
    raw_exports = re.findall(r'^export\((?:"([^"]+)"|([^)]+))\)', ns_txt, re.MULTILINE)
    export_list = [(a or b).strip() for a, b in raw_exports]
    seen_exports: set[str] = set()
    for sym in export_list:
        if sym in seen_exports:
            findings.append(f"NAMESPACE: duplicate export `{sym}`")
        seen_exports.add(sym)
        if sym not in r_defs:
            findings.append(f"NAMESPACE: exported symbol `{sym}` is not defined in R/*.R")

    raw_s3 = re.findall(
        r'^S3method\((?:"([^"]+)"|([^,]+)),(?:"([^"]+)"|([^)]+))\)', ns_txt, re.MULTILINE
    )
    seen_s3: set[str] = set()
    for g1, g2, c1, c2 in raw_s3:
        gen = (g1 or g2).strip()
        cls = (c1 or c2).strip()
        fname = f"{gen}.{cls}"
        if fname in seen_s3:
            findings.append(f"NAMESPACE: duplicate S3method `{fname}`")
        seen_s3.add(fname)
        if fname not in r_defs:
            findings.append(f"NAMESPACE: S3method `{fname}` is not defined in R/*.R")

    # 3. Validate R/namespace.R `so` top-level bindings and all `so$<domain>$<fn>` targets.
    ns_r_txt = _strip_r_comments(ns_r_file.read_text(encoding="utf-8"))
    if "so" not in seen_exports:
        findings.append("NAMESPACE: `so` environment is not exported")

    # Top-level non-domain entries on `so` (e.g., version, info, ingest_table_summary).
    so_top_count = 0
    for m in re.finditer(r"^\s{2}([a-zA-Z0-9_]+)\s*=\s*function\b(.*)$", ns_r_txt, re.MULTILINE):
        fn_name = m.group(1)
        so_top_count += 1
        # Scan up to the matching closing line for target so_* call.
        tail = ns_r_txt[m.start() : m.start() + 300]
        targets = re.findall(r"\b((?:so|rs)_[a-zA-Z0-9_]+)\s*\(", tail)
        if not targets:
            findings.append(f"R/namespace.R: `so${fn_name}` calls no `so_*`/`rs_*` target")
        for tgt in targets:
            if tgt not in r_defs:
                findings.append(f"R/namespace.R: `so${fn_name}` calls undefined target `{tgt}`")
            elif tgt.startswith("so_") and tgt not in seen_exports:
                findings.append(f"R/namespace.R: `so${fn_name}` calls unexported target `{tgt}`")

    seen_domains: set[str] = set()
    domain_bindings_total = 0
    for m in re.finditer(
        r"^\s{2}([a-z_]+)\s*=\s*make_locked_env\(list\(", ns_r_txt, re.MULTILINE
    ):
        dom = m.group(1)
        if dom in seen_domains:
            findings.append(f"R/namespace.R: duplicate domain environment `so${dom}`")
        seen_domains.add(dom)
        idx = m.end()
        depth = 2
        while idx < len(ns_r_txt) and depth > 0:
            if ns_r_txt[idx] == "(":
                depth += 1
            elif ns_r_txt[idx] == ")":
                depth -= 1
            idx += 1
        body = ns_r_txt[m.end() : idx - 2]
        entries = list(re.finditer(r"^\s{4}([a-zA-Z0-9_]+)\s*=\s*function\b", body, re.MULTILINE))
        seen_fns: set[str] = set()
        for k, em in enumerate(entries):
            fn_name = em.group(1)
            domain_bindings_total += 1
            if fn_name in seen_fns:
                findings.append(f"R/namespace.R: duplicate binding `so${dom}${fn_name}`")
            seen_fns.add(fn_name)
            start = em.start()
            end = entries[k + 1].start() if k + 1 < len(entries) else len(body)
            chunk = body[start:end]
            targets = re.findall(r"\b((?:so|rs)_[a-zA-Z0-9_]+)\s*\(", chunk)
            if not targets:
                findings.append(
                    f"R/namespace.R: `so${dom}${fn_name}` has no `so_*`/`rs_*` target call"
                )
            for tgt in targets:
                if tgt not in r_defs:
                    findings.append(
                        f"R/namespace.R: broken target `so${dom}${fn_name}` -> `{tgt}` (undefined)"
                    )
                elif tgt.startswith("so_") and tgt not in seen_exports:
                    findings.append(
                        f"R/namespace.R: broken target `so${dom}${fn_name}` -> `{tgt}` (not exported in NAMESPACE)"
                    )

    # 4. Verify DESCRIPTION Version == src/rust/Cargo.toml package version.
    desc_txt = desc_file.read_text(encoding="utf-8")
    ver_m = re.search(r"^Version:\s*(\S+)", desc_txt, re.MULTILINE)
    desc_ver = ver_m.group(1).strip() if ver_m else "unknown"
    cargo_manifest = tomllib.loads(cargo_file.read_text(encoding="utf-8"))
    cargo_ver = str(cargo_manifest.get("package", {}).get("version", "unknown"))
    if desc_ver != cargo_ver:
        findings.append(
            f"version drift: DESCRIPTION={desc_ver} != src/rust/Cargo.toml={cargo_ver}"
        )

    summary = (
        f"v{desc_ver} synced | {len(seen_exports)} exports, {len(seen_s3)} S3methods, "
        f"{len(seen_domains)} domains ({domain_bindings_total} domain + {so_top_count} root bindings), "
        "0 broken targets"
        if not findings
        else f"{len(findings)} namespace/version consistency violation(s)"
    )
    return CheckResult(
        "namespace-consistency",
        "PASS" if not findings else "FAIL",
        time.monotonic() - t0,
        summary,
        findings,
    )


# ---------------------------------------------------------------------------
# Check 3: Rust panic/unwrap/unsafe & Cargo lint-ratchet guard
# ---------------------------------------------------------------------------


def check_rust_safety(r_root: Path) -> CheckResult:
    t0 = time.monotonic()
    findings: list[str] = []

    cargo_file = r_root / "src" / "rust" / "Cargo.toml"
    if not cargo_file.is_file():
        return CheckResult(
            "rust-safety",
            "FAIL",
            time.monotonic() - t0,
            "missing src/rust/Cargo.toml",
            ["missing src/rust/Cargo.toml"],
        )

    manifest = tomllib.loads(cargo_file.read_text(encoding="utf-8"))
    lints_rust = manifest.get("lints", {}).get("rust", {})
    lints_clippy = manifest.get("lints", {}).get("clippy", {})

    for lint in REQUIRED_RUST_LINTS:
        val = lints_rust.get(lint)
        level = val.get("level") if isinstance(val, dict) else val
        if level not in ("deny", "forbid"):
            findings.append(f"src/rust/Cargo.toml: [lints.rust].{lint} must be 'deny' or 'forbid'")

    for lint in REQUIRED_CLIPPY_LINTS:
        val = lints_clippy.get(lint)
        level = val.get("level") if isinstance(val, dict) else val
        if level not in ("deny", "forbid"):
            findings.append(
                f"src/rust/Cargo.toml: [lints.clippy].{lint} must be 'deny' or 'forbid'"
            )

    rust_src_dir = r_root / "src" / "rust" / "src"
    rs_files = sorted(rust_src_dir.rglob("*.rs")) if rust_src_dir.is_dir() else []
    for path in rs_files:
        rel = path.relative_to(r_root).as_posix()
        raw = path.read_text(encoding="utf-8")
        raw_lines = raw.splitlines()
        stripped = strip_rust_comments_and_strings(raw)
        non_test, _ = split_non_test_and_test(stripped)

        if rel not in ALLOWED_UNSAFE_FILES:
            for rx, label in ((RE_UNSAFE_USE, "unsafe"), (RE_ALLOW_UNSAFE, "allow_unsafe")):
                for m in rx.finditer(non_test):
                    ln = non_test.count("\n", 0, m.start()) + 1
                    snippet = raw_lines[ln - 1].strip() if ln <= len(raw_lines) else ""
                    findings.append(f"{rel}:{ln} [{label}]: {snippet}")

        for label, rx in RUST_FORBIDDEN_PROD:
            for m in rx.finditer(non_test):
                ln = non_test.count("\n", 0, m.start()) + 1
                snippet = raw_lines[ln - 1].strip() if ln <= len(raw_lines) else ""
                findings.append(f"{rel}:{ln} [{label}]: {snippet}")

        # Verify every non-test #[allow(...)] includes `reason = "..."`.
        non_test_raw, _ = split_non_test_and_test(raw)
        for m in RE_ALLOW_ATTR_START.finditer(non_test_raw):
            attr = extract_balanced_bracket(non_test_raw, m.start())
            if not RE_ALLOW_REASON.search(attr):
                ln = non_test_raw.count("\n", 0, m.start()) + 1
                findings.append(f'{rel}:{ln} [bare_allow]: missing `reason = "..."` in {attr}')

    summary = (
        f"verified {len(rs_files)} Rust file(s) & {len(REQUIRED_RUST_LINTS) + len(REQUIRED_CLIPPY_LINTS)} "
        "strict Cargo lints: 0 unsafe/panic/unwrap/bare-allow violations"
        if not findings
        else f"{len(findings)} Rust safety/lint violation(s)"
    )
    return CheckResult(
        "rust-safety",
        "PASS" if not findings else "FAIL",
        time.monotonic() - t0,
        summary,
        findings,
    )


# ---------------------------------------------------------------------------
# Check 4: OSS Hygiene & Ratchet Schema Validation
# ---------------------------------------------------------------------------


def _strip_markdown_code(text: str) -> str:
    def _keep_newlines(match: re.Match[str]) -> str:
        return "\n" * match.group(0).count("\n")

    return RE_INLINE_CODE.sub("", RE_FENCED_CODE.sub(_keep_newlines, text))


def validate_ratchet_schema(ratchet_path: Path) -> tuple[dict[str, Any] | None, list[str]]:
    findings: list[str] = []
    if not ratchet_path.is_file():
        return None, [f"missing ratchet baseline file: {ratchet_path.name}"]

    try:
        data = json.loads(ratchet_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return None, [f"invalid JSON in tools/parity_ratchet.json: {exc}"]

    if not isinstance(data, dict):
        return None, ["tools/parity_ratchet.json root must be a JSON object"]

    if data.get("schema_version") != 1:
        findings.append("tools/parity_ratchet.json: `schema_version` must be 1")

    for req_key in (
        "tracked_tier_a_gaps",
        "tracked_enum_variant_gaps",
        "tracked_bayes_dsl_gaps",
        "tracked_infer_gaps",
    ):
        if req_key not in data:
            findings.append(f"tools/parity_ratchet.json: missing required key `{req_key}`")

    # Validate dict-of-sorted-unique-lists fields.
    for dict_key in ("tracked_tier_a_gaps", "tracked_enum_variant_gaps"):
        val = data.get(dict_key)
        if not isinstance(val, dict):
            findings.append(f"tools/parity_ratchet.json: `{dict_key}` must be a JSON object")
            continue
        keys = list(val.keys())
        if keys != sorted(keys):
            findings.append(f"tools/parity_ratchet.json: `{dict_key}` keys must be sorted")
        for k, items in val.items():
            if not isinstance(items, list) or not all(isinstance(x, str) for x in items):
                findings.append(
                    f"tools/parity_ratchet.json: `{dict_key}[{k!r}]` must be a list of strings"
                )
                continue
            if not items:
                findings.append(
                    f"tools/parity_ratchet.json: `{dict_key}[{k!r}]` must not be empty (remove resolved key)"
                )
            if items != sorted(set(items)):
                findings.append(
                    f"tools/parity_ratchet.json: `{dict_key}[{k!r}]` must be sorted & deduplicated"
                )

    # Validate sorted-unique-list fields.
    for list_key in ("tracked_bayes_dsl_gaps", "tracked_infer_gaps"):
        val = data.get(list_key)
        if not isinstance(val, list) or not all(isinstance(x, str) for x in val):
            findings.append(f"tools/parity_ratchet.json: `{list_key}` must be a list of strings")
            continue
        if val != sorted(set(val)):
            findings.append(
                f"tools/parity_ratchet.json: `{list_key}` must be sorted & deduplicated"
            )

    return data, findings


def check_oss_hygiene(r_root: Path, ratchet_path: Path) -> CheckResult:
    t0 = time.monotonic()
    findings: list[str] = []

    _, schema_findings = validate_ratchet_schema(ratchet_path)
    findings.extend(schema_findings)

    files_to_scan: list[Path] = []
    if (r_root / ".git").exists():
        tracked = run_cmd(["git", "ls-files"], cwd=r_root)
        if tracked.returncode == 0:
            for line in tracked.stdout.splitlines():
                rel = line.strip()
                if not rel:
                    continue
                for label, rx in FORBIDDEN_TRACKED_PATHS:
                    if rx.search(rel) and not rel.endswith(".env.example"):
                        findings.append(f"{rel}: forbidden {label}")

        ls = run_cmd(
            ["git", "ls-files", "--cached", "--others", "--exclude-standard"],
            cwd=r_root,
        )
        if ls.returncode == 0:
            seen: set[str] = set()
            for line in ls.stdout.splitlines():
                rel = line.strip()
                if not rel or rel in seen or rel == "tools/check_r_parity.py":
                    continue
                seen.add(rel)
                p = r_root / rel
                if p.is_file() and p.suffix.lower() not in BINARY_EXTS:
                    files_to_scan.append(p)

    if not files_to_scan:
        for p in sorted(r_root.rglob("*")):
            if not p.is_file() or p.suffix.lower() in BINARY_EXTS:
                continue
            rel = p.relative_to(r_root).as_posix()
            if (
                rel.startswith((".git/", "src/rust/target/", "target/"))
                or rel == "tools/check_r_parity.py"
            ):
                continue
            files_to_scan.append(p)

    all_patterns = [*HYGIENE_FORBIDDEN, *SECRET_PATTERNS]
    for p in files_to_scan:
        try:
            text = p.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        rel = p.relative_to(r_root).as_posix()
        for label, rx in all_patterns:
            m = rx.search(text)
            if m:
                lineno = text.count("\n", 0, m.start()) + 1
                findings.append(f"{rel}:{lineno}: forbidden {label} ({m.group(0)[:60]})")

        if rel in ("README.md", "NEWS.md", "AGENTS.md"):
            clean_md = _strip_markdown_code(text)
            for m in RE_MD_LINK.finditer(clean_md):
                raw_href = m.group(1).strip()
                if not raw_href:
                    continue
                href = raw_href.split()[0].strip("<>")
                if not href or href.startswith(("http://", "https://", "mailto:", "#")):
                    continue
                if not (p.parent / href).resolve().exists():
                    lineno = clean_md.count("\n", 0, m.start()) + 1
                    findings.append(f"{rel}:{lineno}: broken relative link ({href})")

    summary = (
        f"scanned {len(files_to_scan)} file(s) & validated tools/parity_ratchet.json: OSS-clean"
        if not findings
        else f"{len(findings)} OSS-hygiene / ratchet-schema violation(s)"
    )
    return CheckResult(
        "oss-hygiene",
        "PASS" if not findings else "FAIL",
        time.monotonic() - t0,
        summary,
        findings,
    )


# ---------------------------------------------------------------------------
# Check 5: Cross-repo shrinking parity ratchet against upstream `so-dev`
# ---------------------------------------------------------------------------


def _relative_label(target: Path, base: Path) -> str:
    try:
        return Path(os.path.relpath(target, base)).as_posix()
    except ValueError:
        return target.name


def resolve_so_dev_repo(
    r_root: Path,
    *,
    so_dev_arg: str | None,
    no_so_dev: bool,
) -> tuple[Path | None, str | None, str | None]:
    """Locate companion `so-dev` checkout.

    Returns `(path, rel_label, error_msg)`.
    - If `no_so_dev` is True: returns `(None, None, None)` (graceful skip).
    - If `so_dev_arg` is explicitly provided and invalid: returns `(None, None, error_msg)`.
    - If auto-detected sibling `../so-dev` is absent: returns `(None, None, None)` (graceful skip).
    """
    if no_so_dev:
        return None, None, None

    if so_dev_arg is not None:
        raw = Path(so_dev_arg)
        candidate = raw.resolve() if raw.is_absolute() or raw.exists() else (r_root / raw).resolve()
        parity_py = candidate / "tools" / "rust_surface_parity.py"
        policy_toml = candidate / "tools" / "policy.toml"
        if not (parity_py.is_file() and policy_toml.is_file()):
            return (
                None,
                None,
                f"explicit --so-dev path `{_relative_label(candidate, r_root)}` does not contain "
                "tools/rust_surface_parity.py and tools/policy.toml",
            )
        return candidate, _relative_label(candidate, r_root), None

    candidate = (r_root.parent / "so-dev").resolve()
    parity_py = candidate / "tools" / "rust_surface_parity.py"
    policy_toml = candidate / "tools" / "policy.toml"
    if parity_py.is_file() and policy_toml.is_file():
        return candidate, _relative_label(candidate, r_root), None
    return None, None, None


def _load_rust_surface_parity(so_dev_root: Path) -> Any:
    module_path = so_dev_root / "tools" / "rust_surface_parity.py"
    spec = importlib.util.spec_from_file_location("_so_dev_rust_surface_parity", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError("unable to load rust_surface_parity.py module spec")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_cross_repo_ratchet(
    r_root: Path,
    ratchet_path: Path,
    *,
    so_dev_arg: str | None,
    no_so_dev: bool,
) -> tuple[CheckResult, dict[str, Any]]:
    t0 = time.monotonic()

    so_dev_root, so_dev_label, err = resolve_so_dev_repo(
        r_root, so_dev_arg=so_dev_arg, no_so_dev=no_so_dev
    )
    if err is not None:
        return (
            CheckResult("cross-repo-ratchet", "FAIL", time.monotonic() - t0, err, [err]),
            {"skipped": False, "error": err},
        )
    if so_dev_root is None or so_dev_label is None:
        reason = (
            "skipped (--no-so-dev single-repo CI mode)"
            if no_so_dev
            else "skipped (companion ../so-dev checkout not present)"
        )
        return (
            CheckResult("cross-repo-ratchet", "SKIP", time.monotonic() - t0, reason),
            {"skipped": True, "reason": reason},
        )

    ratchet, schema_findings = validate_ratchet_schema(ratchet_path)
    if ratchet is None or schema_findings:
        return (
            CheckResult(
                "cross-repo-ratchet",
                "FAIL",
                time.monotonic() - t0,
                "invalid tools/parity_ratchet.json",
                schema_findings,
            ),
            {"skipped": False},
        )

    policy_cfg = tomllib.loads((so_dev_root / "tools" / "policy.toml").read_text(encoding="utf-8"))
    crate_tiers: dict[str, str] = policy_cfg["architecture"]["tiers"]
    rsp = _load_rust_surface_parity(so_dev_root)
    parity = rsp.scan_rust_surface_parity(so_dev_root, crate_tiers, r_repo=r_root)
    r_surf = parity["r_surface"]
    if not r_surf.get("available"):
        msg = "upstream scanner failed to detect r-statoxide DESCRIPTION"
        return (
            CheckResult("cross-repo-ratchet", "FAIL", time.monotonic() - t0, msg, [msg]),
            {"skipped": False},
        )

    findings: list[str] = []

    # 1. Tier-A gaps (strict bidirectional shrinking ratchet).
    actual_tier_a: set[tuple[str, str]] = set()
    for crate, info in r_surf["per_crate"].items():
        for sym in info["tier_a_missing_exposed_in_py"] + info["tier_a_missing_rust_only"]:
            actual_tier_a.add((crate, sym))

    tracked_tier_a: set[tuple[str, str]] = {
        (crate, sym)
        for crate, syms in ratchet["tracked_tier_a_gaps"].items()
        for sym in syms
    }
    new_tier_a = sorted(actual_tier_a - tracked_tier_a)
    stale_tier_a = sorted(tracked_tier_a - actual_tier_a)
    if new_tier_a:
        findings.append(
            f"new untracked Tier-A gaps ({len(new_tier_a)}): "
            + ", ".join(f"{c}::{s}" for c, s in new_tier_a[:25])
            + (" ..." if len(new_tier_a) > 25 else "")
            + " — bind in r-statoxide or explicitly ratchet if intentional"
        )
    if stale_tier_a:
        findings.append(
            f"stale tracked_tier_a_gaps now resolved ({len(stale_tier_a)}): "
            + ", ".join(f"{c}::{s}" for c, s in stale_tier_a[:25])
            + (" ..." if len(stale_tier_a) > 25 else "")
            + " — remove from tools/parity_ratchet.json to shrink the ratchet"
        )

    # 2. Enum variant gaps on exposed enums.
    actual_enum_vars: set[tuple[str, str]] = set()
    actual_enum_names: set[str] = set()
    for eg in r_surf["missing_enum_variants_on_exposed_enums"]:
        enum_key = f"{eg['crate']}::{eg['enum']}"
        actual_enum_names.add(enum_key)
        for var in eg["missing_variants"]:
            actual_enum_vars.add((enum_key, var))

    tracked_enum_vars: set[tuple[str, str]] = {
        (enum_key, var)
        for enum_key, variants in ratchet["tracked_enum_variant_gaps"].items()
        for var in variants
    }
    new_enum_vars = sorted(actual_enum_vars - tracked_enum_vars)
    stale_enum_vars = sorted(tracked_enum_vars - actual_enum_vars)
    if new_enum_vars:
        findings.append(
            f"new untracked enum variant gaps ({len(new_enum_vars)}): "
            + ", ".join(f"{ek}::{v}" for ek, v in new_enum_vars)
        )
    if stale_enum_vars:
        findings.append(
            f"stale tracked_enum_variant_gaps now resolved ({len(stale_enum_vars)}): "
            + ", ".join(f"{ek}::{v}" for ek, v in stale_enum_vars)
            + " — remove from tools/parity_ratchet.json to shrink the ratchet"
        )

    # 3. Bayesian ModelBuilder DSL ops gaps.
    actual_bayes_dsl: set[str] = set(r_surf["model_builder_missing_non_plumbing"])
    tracked_bayes_dsl: set[str] = set(ratchet["tracked_bayes_dsl_gaps"])
    new_bayes_dsl = sorted(actual_bayes_dsl - tracked_bayes_dsl)
    stale_bayes_dsl = sorted(tracked_bayes_dsl - actual_bayes_dsl)
    if new_bayes_dsl:
        findings.append(
            f"new untracked ModelBuilder DSL gaps ({len(new_bayes_dsl)}): "
            + ", ".join(new_bayes_dsl)
        )
    if stale_bayes_dsl:
        findings.append(
            f"stale tracked_bayes_dsl_gaps now resolved ({len(stale_bayes_dsl)}): "
            + ", ".join(stale_bayes_dsl)
            + " — remove from tools/parity_ratchet.json to shrink the ratchet"
        )

    # 4. so-infer capability gaps (`PreparedFeOls`).
    actual_infer_gaps: set[str] = (
        {"PreparedFeOls"} if r_surf.get("infer_missing_prepared_fe_ols") else set()
    )
    tracked_infer_gaps: set[str] = set(ratchet["tracked_infer_gaps"])
    new_infer_gaps = sorted(actual_infer_gaps - tracked_infer_gaps)
    stale_infer_gaps = sorted(tracked_infer_gaps - actual_infer_gaps)
    if new_infer_gaps:
        findings.append(
            f"new untracked so-infer gaps ({len(new_infer_gaps)}): " + ", ".join(new_infer_gaps)
        )
    if stale_infer_gaps:
        findings.append(
            f"stale tracked_infer_gaps now resolved ({len(stale_infer_gaps)}): "
            + ", ".join(stale_infer_gaps)
            + " — remove from tools/parity_ratchet.json to shrink the ratchet"
        )

    metrics = {
        "skipped": False,
        "so_dev_repo": so_dev_label,
        "r_package_version": r_surf["r_package_version"],
        "so_dev_version": r_surf["so_dev_workspace_version"],
        "tier_a_gaps": {
            "actual": len(actual_tier_a),
            "baseline": len(tracked_tier_a),
            "new": [f"{c}::{s}" for c, s in new_tier_a],
            "stale": [f"{c}::{s}" for c, s in stale_tier_a],
        },
        "enum_variant_gaps": {
            "actual_enums": len(actual_enum_names),
            "actual_variants": len(actual_enum_vars),
            "baseline_enums": len(ratchet["tracked_enum_variant_gaps"]),
            "baseline_variants": len(tracked_enum_vars),
            "new": [f"{ek}::{v}" for ek, v in new_enum_vars],
            "stale": [f"{ek}::{v}" for ek, v in stale_enum_vars],
        },
        "bayes_dsl_gaps": {
            "actual": len(actual_bayes_dsl),
            "baseline": len(tracked_bayes_dsl),
            "new": new_bayes_dsl,
            "stale": stale_bayes_dsl,
        },
        "infer_gaps": {
            "actual": len(actual_infer_gaps),
            "baseline": len(tracked_infer_gaps),
            "new": new_infer_gaps,
            "stale": stale_infer_gaps,
        },
    }

    summary = (
        f"vs {so_dev_label} (v{r_surf['so_dev_workspace_version']}) | "
        f"Tier-A {len(actual_tier_a)}/{len(tracked_tier_a)}, "
        f"Enums {len(actual_enum_names)}/{len(actual_enum_vars)}v, "
        f"BayesDSL {len(actual_bayes_dsl)}/{len(tracked_bayes_dsl)}, "
        f"Infer {len(actual_infer_gaps)}/{len(tracked_infer_gaps)} (0 new, 0 stale)"
        if not findings
        else f"{len(findings)} shrinking-ratchet violation(s) vs {so_dev_label}"
    )
    return (
        CheckResult(
            "cross-repo-ratchet",
            "PASS" if not findings else "FAIL",
            time.monotonic() - t0,
            summary,
            findings,
        ),
        metrics,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Permanent mechanical parity, wrapper-sync, safety, and OSS-hygiene gate for r-statoxide."
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Enforce all parity gates and exit non-zero on any failure (default behavior).",
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--so-dev",
        default=None,
        help="Path to companion `so-dev` checkout for cross-repo shrinking parity ratchet.",
    )
    group.add_argument(
        "--no-so-dev",
        action="store_true",
        help="Skip cross-repo shrinking ratchet (for single-repo CI without `so-dev`).",
    )
    parser.add_argument(
        "--ratchet",
        default=None,
        help="Optional override path to `parity_ratchet.json` (defaults to tools/parity_ratchet.json).",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit machine-readable JSON report to stdout.",
    )
    args = parser.parse_args(argv)

    ratchet_path = (
        Path(args.ratchet).resolve()
        if args.ratchet is not None
        else DEFAULT_RATCHET_PATH
    )

    results = [
        check_savvy_wrappers_sync(R_REPO_ROOT),
        check_namespace_consistency(R_REPO_ROOT),
        check_rust_safety(R_REPO_ROOT),
        check_oss_hygiene(R_REPO_ROOT, ratchet_path),
    ]
    cross_res, cross_metrics = check_cross_repo_ratchet(
        R_REPO_ROOT,
        ratchet_path,
        so_dev_arg=args.so_dev,
        no_so_dev=args.no_so_dev,
    )
    results.append(cross_res)

    ok = all(r.passed for r in results)

    if args.json:
        payload = {
            "ok": ok,
            "checks": [r.to_dict() for r in results],
            "cross_repo_metrics": cross_metrics,
        }
        print(json.dumps(payload, indent=2))
    else:
        print("\n=== r-statoxide Parity & Hygiene Gate ===")
        for r in results:
            print(f"  [{r.status:<4s}] {r.name:<22s} ({r.duration_s:4.2f}s)  {r.summary}")
            for f in r.findings[:25]:
                print(f"         - {f}")
        passed_n = sum(1 for r in results if r.status == "PASS")
        skipped_n = sum(1 for r in results if r.status == "SKIP")
        failed_n = sum(1 for r in results if r.status == "FAIL")
        print(
            f"Overall: {'PASS' if ok else 'FAIL'} "
            f"(pass={passed_n}, skip={skipped_n}, fail={failed_n})"
        )

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
