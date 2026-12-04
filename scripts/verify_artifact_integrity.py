#!/usr/bin/env python3
"""Standalone Integrity, Security, and Reproducibility Verifier (Pure Python Stdlib).

Verifies the CalFrame Scientific Reports results-only reproducibility archive:
  1. SHA256SUMS.txt completeness and byte-exact digest parity for all data/ and scripts/ files.
  2. Strict IP boundary: zero compiler source code, zero bytecode/QASM debris, stdlib-only scripts.
  3. JSON validity and zero NaN/Inf values across all data/*.json artifacts.
  4. Privacy and credential hygiene: zero local user paths, cloud CRNs, API tokens, or raw runtime job IDs.
  5. Deterministic table reproduction via `scripts/reproduce_tables.py --check-only`.

ZERO external dependencies (Python 3.10+ standard library only).
Usage:
  python -B scripts/verify_artifact_integrity.py
  python -B scripts/verify_artifact_integrity.py --json
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys


ARTIFACT_ROOT = Path(__file__).resolve().parents[1]

ALLOWED_PY_FILES = {
    'scripts/reproduce_tables.py',
    'scripts/verify_artifact_integrity.py',
}

FORBIDDEN_EXTS = {'.pyc', '.pyo', '.qasm', '.key', '.pem', '.env'}
FORBIDDEN_DIRS = {'__pycache__', 'src', 'nnc'}

# Patterns are constructed from fragments so this script itself never contains
# literal sensitive substrings that could trip independent text scanners.
SENSITIVE_PATTERNS: dict[str, re.Pattern[str]] = {
    'local_win_path': re.compile(r'[A-Za-z]:[\\/]' + 'Users' + r'[\\/]', re.I),
    'local_unix_path': re.compile(r'(?:/' + 'Users' + r'/|/' + 'home' + r'/[A-Za-z0-9._-]+/)'),
    'cloud_crn': re.compile('crn:' + 'v1:', re.I),
    'ibm_account_tag': re.compile('ibm-' + 'free-?', re.I),
    'credential_token': re.compile(r'(?:' + 'gh' + r'p_[A-Za-z0-9]{20,}|' + 'github_' + r'pat_[A-Za-z0-9_]{20,}|' + 'AI' + r'za[0-9A-Za-z_-]{30,}|' + 'api' + r'_?key\s*[:=]\s*["\'][A-Za-z0-9_-]{12,})', re.I),
    'private_src_ref': re.compile('src' + r'[\\/]' + 'nnc', re.I),
}

# Raw IBM Runtime job IDs are 20-char lowercase base36 tokens starting with c/d
# containing both letters and digits, not part of 64-char SHA-256 hex digests.
RAW_JOB_ID_TOKEN_RE = re.compile(r'(?<![0-9a-fA-F])([cd][0-9a-z]{19})(?![0-9a-fA-F])')


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b''):
            h.update(chunk)
    return h.hexdigest()


def iter_archive_files(root: Path) -> list[Path]:
    out: list[Path] = []
    for p in sorted(root.rglob('*')):
        rel_parts = p.relative_to(root).parts
        if '.git' in rel_parts:
            continue
        if p.is_file():
            out.append(p)
    return out


def check_sha256_manifest(root: Path) -> dict:
    manifest_path = root / 'SHA256SUMS.txt'
    errors: list[str] = []
    if not manifest_path.exists():
        return {'ok': False, 'checked': 0, 'errors': ['SHA256SUMS.txt missing']}

    listed: dict[str, str] = {}
    for lineno, raw_line in enumerate(manifest_path.read_text(encoding='utf-8').splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            errors.append(f'SHA256SUMS.txt line {lineno}: malformed entry {raw_line!r}')
            continue
        digest, rel = parts[0].lower(), parts[1].lstrip('*').replace('\\', '/')
        if not re.fullmatch(r'[0-9a-f]{64}', digest):
            errors.append(f'SHA256SUMS.txt line {lineno}: invalid hex digest {digest!r}')
            continue
        listed[rel] = digest

    for rel, expected in sorted(listed.items()):
        fpath = root / rel
        if not fpath.exists():
            errors.append(f'SHA256SUMS.txt listed file missing: {rel}')
            continue
        actual = sha256_file(fpath)
        if actual != expected:
            errors.append(f'SHA-256 mismatch for {rel}: expected={expected[:16]}... actual={actual[:16]}...')

    # Verify complete coverage of all files under data/ and scripts/
    expected_covered = {
        p.relative_to(root).as_posix()
        for p in iter_archive_files(root)
        if p.relative_to(root).parts[0] in ('data', 'scripts')
    }
    uncovered = sorted(expected_covered - set(listed.keys()))
    for rel in uncovered:
        errors.append(f'File under data/ or scripts/ not listed in SHA256SUMS.txt: {rel}')

    return {'ok': not errors, 'checked': len(listed), 'errors': errors}


def check_ip_boundary(root: Path) -> dict:
    errors: list[str] = []
    py_files: list[str] = []
    stdlib_names = set(sys.stdlib_module_names) | {'__future__'}

    for p in sorted(root.rglob('*')):
        rel_parts = p.relative_to(root).parts
        if '.git' in rel_parts:
            continue
        if p.is_dir() and p.name in FORBIDDEN_DIRS:
            errors.append(f'Forbidden directory present: {p.relative_to(root).as_posix()}')
            continue
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if p.suffix.lower() in FORBIDDEN_EXTS:
            errors.append(f'Forbidden file extension present: {rel}')
        if p.suffix.lower() == '.py':
            py_files.append(rel)
            if rel not in ALLOWED_PY_FILES:
                errors.append(f'Unexpected Python source file outside allowlist: {rel}')
            tree = ast.parse(p.read_text(encoding='utf-8'), filename=rel)
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        top = alias.name.split('.')[0]
                        if top not in stdlib_names:
                            errors.append(f'Non-stdlib import {top!r} in {rel}')
                elif isinstance(node, ast.ImportFrom):
                    if node.module:
                        top = node.module.split('.')[0]
                        if top not in stdlib_names:
                            errors.append(f'Non-stdlib from-import {top!r} in {rel}')

    return {'ok': not errors, 'python_files': sorted(py_files), 'errors': errors}


def _count_nonfinite(obj) -> int:
    if isinstance(obj, float):
        return 1 if (math.isnan(obj) or math.isinf(obj)) else 0
    if isinstance(obj, dict):
        return sum(_count_nonfinite(v) for v in obj.values())
    if isinstance(obj, list):
        return sum(_count_nonfinite(v) for v in obj)
    return 0


def check_json_finiteness(root: Path) -> dict:
    errors: list[str] = []
    json_files = sorted((root / 'data').rglob('*.json'))
    for p in json_files:
        rel = p.relative_to(root).as_posix()
        try:
            obj = json.loads(p.read_text(encoding='utf-8'))
        except Exception as exc:
            errors.append(f'Invalid JSON in {rel}: {exc}')
            continue
        bad = _count_nonfinite(obj)
        if bad > 0:
            errors.append(f'Found {bad} NaN/Inf float(s) in {rel}')
    return {'ok': not errors, 'json_files_checked': len(json_files), 'errors': errors}


def check_leaks(root: Path) -> dict:
    errors: list[str] = []
    files_scanned = 0
    for p in iter_archive_files(root):
        rel = p.relative_to(root).as_posix()
        try:
            text = p.read_text(encoding='utf-8')
        except UnicodeDecodeError:
            continue
        files_scanned += 1
        for pname, pat in SENSITIVE_PATTERNS.items():
            m = pat.search(text)
            if m:
                errors.append(f'Sensitive pattern [{pname}] matched in {rel}: {m.group(0)!r}')
        for m in RAW_JOB_ID_TOKEN_RE.finditer(text):
            tok = m.group(1)
            # Filter out purely alphabetic English words or purely numeric strings
            if any(ch.isdigit() for ch in tok) and any(ch.isalpha() for ch in tok):
                # Also exclude known benchmark/metric identifiers if any contain underscores (already excluded by regex)
                # IBM Runtime job IDs include non-hex letters [g-z] or digits mixed across 20 chars
                if any(ch in 'ghijklmnopqrstuvwxyz' for ch in tok[1:]):
                    errors.append(f'Potential raw runtime job ID matched in {rel}: {tok!r}')
    return {'ok': not errors, 'files_scanned': files_scanned, 'errors': errors}


def check_table_reproduction(root: Path) -> dict:
    script = root / 'scripts' / 'reproduce_tables.py'
    proc = subprocess.run(
        [sys.executable, '-B', str(script), '--artifact-root', str(root), '--check-only'],
        capture_output=True,
        text=True,
        check=False,
    )
    ok = proc.returncode == 0
    return {
        'ok': ok,
        'exit_code': proc.returncode,
        'stdout': proc.stdout.strip(),
        'stderr': proc.stderr.strip(),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description='Verify integrity, privacy hygiene, IP boundary, and table parity of the CalFrame results archive.')
    parser.add_argument('--artifact-root', type=Path, default=ARTIFACT_ROOT)
    parser.add_argument('--json', action='store_true', help='Emit structured JSON verification report.')
    args = parser.parse_args(argv)

    report = {
        'artifact_root': args.artifact_root.name,
        'sha256_manifest': check_sha256_manifest(args.artifact_root),
        'ip_boundary': check_ip_boundary(args.artifact_root),
        'json_finiteness': check_json_finiteness(args.artifact_root),
        'privacy_and_leak_scan': check_leaks(args.artifact_root),
        'table_reproduction': check_table_reproduction(args.artifact_root),
    }
    overall_ok = all(section['ok'] for section in report.values() if isinstance(section, dict))
    report['ok'] = overall_ok

    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        status = 'PASS' if overall_ok else 'FAIL'
        print(f'[{status}] CalFrame Results Archive Verification')
        print(f'  1. SHA256SUMS manifest : {"PASS" if report["sha256_manifest"]["ok"] else "FAIL"} ({report["sha256_manifest"]["checked"]} files)')
        print(f'  2. IP boundary / stdlib: {"PASS" if report["ip_boundary"]["ok"] else "FAIL"} ({len(report["ip_boundary"]["python_files"])} allowed .py scripts)')
        print(f'  3. JSON finiteness     : {"PASS" if report["json_finiteness"]["ok"] else "FAIL"} ({report["json_finiteness"]["json_files_checked"]} JSON files, 0 NaNs)')
        print(f'  4. Privacy & leak scan : {"PASS" if report["privacy_and_leak_scan"]["ok"] else "FAIL"} ({report["privacy_and_leak_scan"]["files_scanned"]} files scanned, 0 leaks)')
        print(f'  5. Table reproduction  : {"PASS" if report["table_reproduction"]["ok"] else "FAIL"} ({report["table_reproduction"]["stdout"]})')
        if not overall_ok:
            for k, sec in report.items():
                if isinstance(sec, dict) and not sec.get('ok'):
                    for err in sec.get('errors', []):
                        print(f'  ERROR [{k}]: {err}', file=sys.stderr)
                    if sec.get('stderr'):
                        print(f'  STDERR [{k}]: {sec["stderr"]}', file=sys.stderr)

    return 0 if overall_ok else 1


if __name__ == '__main__':
    raise SystemExit(main())
