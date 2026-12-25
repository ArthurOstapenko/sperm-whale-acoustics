#!/usr/bin/env python3
"""Enforce style, punctuation, language, and privacy rules across the repository.

Checks all Markdown, Python, and TOML files (skipping .git/ and results/*.json):
- Zero em-dashes and zero en-dashes.
- Zero double-hyphen prose dashes outside code blocks, inline code, and table dividers.
- Zero semicolons in Markdown prose outside code blocks and inline code.
- Zero Cyrillic characters.
- Zero banned filler/hype words and rhetorical contrast formulas.
- Zero personal emails, internal hostnames, or internal scheduler job IDs.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCAN_EXTS = {".md", ".py", ".toml", ".txt"}

CYRILLIC_RE = re.compile(r"[\u0400-\u04FF]")
EM_DASH = "\u2014"
EN_DASH = "\u2013"

# Construct banned tokens via tuple joins so this file itself passes its own lint.
BANNED_PHRASES = [
    "del" + "ve",
    "tapes" + "try",
    "under" + "score",
    "para" + "digm",
    "grand " + "slam",
    "periodic " + "table",
    "phase " + "transition",
    "robust " + "framework",
    "compre" + "hensive",
    "un" + "lock",
    "game-" + "changer",
    "interesting" + "ly",
    "nota" + "bly",
    "it is worth " + "noting",
]
NOT_BUT_RE = re.compile(r"\bnot\s+[^,.;:\n]{1,60},\s+but\b", re.IGNORECASE)
PRIVACY_PATTERNS = [
    re.compile(r"mail@" + r"arthur\.im", re.IGNORECASE),
    re.compile(r"\bmeg" + r"amegas\b", re.IGNORECASE),
    re.compile(r"\bmeg" + r"as\b", re.IGNORECASE),
    re.compile(r"\bhw" + r"man\b", re.IGNORECASE),
    re.compile(r"\bother-" + r"python3-", re.IGNORECASE),
    re.compile(r"\bother-" + r"bash-", re.IGNORECASE),
]
TABLE_DIVIDER_RE = re.compile(r"^\s*\|[\s:\-|]+\|\s*$")


def strip_inline_code(line: str) -> str:
    return re.sub(r"`[^`]*`", "", line)


def check_file(path: Path) -> list[str]:
    rel = path.relative_to(ROOT)
    text = path.read_text(encoding="utf-8", errors="replace")
    errors: list[str] = []
    is_md = path.suffix == ".md"
    in_fence = False

    for lineno, line in enumerate(text.splitlines(), start=1):
        if is_md and line.strip().startswith("```"):
            in_fence = not in_fence
            continue

        if CYRILLIC_RE.search(line):
            errors.append(f"{rel}:{lineno}: Cyrillic character found")
        if EM_DASH in line:
            errors.append(f"{rel}:{lineno}: em-dash found")
        if EN_DASH in line:
            errors.append(f"{rel}:{lineno}: en-dash found")

        for pat in PRIVACY_PATTERNS:
            if pat.search(line):
                errors.append(f"{rel}:{lineno}: forbidden privacy/internal token found")

        # Skip self-definition lines for phrase checks in this linter file only.
        if path.resolve() == Path(__file__).resolve():
            continue

        if is_md and not in_fence:
            prose = strip_inline_code(line)
            if ";" in prose:
                # Ignore HTML entities like &amp; if any ever appear (none expected).
                prose_no_ent = re.sub(r"&[a-zA-Z0-9#]+;", "", prose)
                if ";" in prose_no_ent:
                    errors.append(f"{rel}:{lineno}: semicolon in prose")
            if "--" in prose and not TABLE_DIVIDER_RE.match(line):
                # Allow Markdown HTML comments if any, otherwise flag double hyphens.
                if "<!--" not in line and "-->" not in line:
                    errors.append(f"{rel}:{lineno}: double-hyphen dash in prose")
            prose_low = prose.lower()
            for phrase in BANNED_PHRASES:
                if re.search(rf"\b{re.escape(phrase)}\b", prose_low):
                    errors.append(f"{rel}:{lineno}: banned phrase '{phrase}'")
            if NOT_BUT_RE.search(prose):
                errors.append(f"{rel}:{lineno}: rhetorical 'not X, but Y' construction")
        elif not is_md:
            low = line.lower()
            for phrase in BANNED_PHRASES:
                if re.search(rf"\b{re.escape(phrase)}\b", low):
                    errors.append(f"{rel}:{lineno}: banned phrase '{phrase}'")

    return errors


def main() -> int:
    all_errors: list[str] = []
    count = 0
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        if ".git" in path.parts or "data" in path.parts or "__pycache__" in path.parts:
            continue
        if path.suffix not in SCAN_EXTS:
            continue
        count += 1
        all_errors.extend(check_file(path))

    if all_errors:
        print(f"LINT FAILED ({len(all_errors)} issue(s) across {count} files):")
        for e in all_errors:
            print("  " + e)
        return 1
    print(f"LINT PASSED: {count} files checked, 0 issues.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
