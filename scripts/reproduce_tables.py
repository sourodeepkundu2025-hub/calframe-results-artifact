#!/usr/bin/env python3
"""Deterministic Table Reproducer for the CalFrame Scientific Reports Archive.

Reads the sanitized frozen experimental JSON artifacts directly from `data/`
and deterministically reproduces and verifies every printed cell of:
  - 3            : Full 2x2x2 component factorial + selective flush + CalFrame-R
  - 4            : Topology-stratified 2x2x2 makespan decomposition
  - 9            : Physical 10-qubit IBM Heron r2 Hellinger fidelity (original 3-QPU)
  - 10           : Workload-clustered paired contrasts + exact Holm-Bonferroni p-values
  - 11           : Phase-sensitive {X,Y,Z} validation + 29-term synthetic-weight LiH audit
  - v6_z         : Counterbalanced interleaved 2-chip repeat (ibm_fez & held-out ibm_kingston)
  - v6_contrasts : V6 interleaved workload-clustered contrasts + exact Holm-2 / Holm-7 p-values
  - v6_phase     : V6 randomized-order {X,Y,Z} & 29-term synthetic-weight LiH repeat (ibm_fez)

ZERO external dependencies (Python 3.10+ standard library only).
Usage:
  python -B scripts/reproduce_tables.py
  python -B scripts/reproduce_tables.py --markdown
  python -B scripts/reproduce_tables.py --json
  python -B scripts/reproduce_tables.py --check-only
"""
from __future__ import annotations

import argparse
from decimal import Decimal, ROUND_HALF_UP
import json
import math
from pathlib import Path
import sys


ARTIFACT_ROOT = Path(__file__).resolve().parents[1]

FROZEN_INPUTS = {
    'factorial': 'data/benchmarks/FACTORIAL_2X2X2.json',
    'hybrid_analysis': 'data/benchmarks/HYBRID_PAULI_CALENDAR_ANALYSIS.json',
    'summary_3qpu': 'data/qpu_raw_counts/SUMMARY_3QPU.json',
    'raw_counts_3qpu': 'data/qpu_raw_counts/RAW_COUNTS_3QPU.json',
    'preflight_manifest': 'data/qpu_raw_counts/PREFLIGHT_MANIFEST.json',
    'clustered_stats': 'data/benchmarks/CLUSTERED_STATS_3QPU.json',
    'finite_shot': 'data/benchmarks/FINITE_SHOT_CONTROLS.json',
    'phase_results': 'data/qpu_raw_counts/PHASE_QPU_RESULTS.json',
    'phase_preflight': 'data/qpu_raw_counts/PHASE_QPU_PREFLIGHT.json',
    'v6_raw_counts': 'data/qpu_raw_counts/RAW_COUNTS_V6_INTERLEAVED.json',
    'v6_results': 'data/qpu_raw_counts/INTERLEAVED_QPU_RESULTS_V6.json',
}

QPUS = ('ibm_fez', 'ibm_marrakesh', 'ibm_kingston')
V6_QPUS = ('ibm_fez', 'ibm_kingston')
PHASE_WORKLOADS = ('lih_6q_slice_b', 'h2o_8q_slice_b', 'labs_10q_slice_b')
PHASE_BASES = ('X', 'Y', 'Z')


# ---------------------------------------------------------------------------
# Pure-Stdlib Rounding, Formatting, and Exact Non-Parametric Helpers
# ---------------------------------------------------------------------------

def r_half_up(value: float, digits: int) -> str:
    q = Decimal('1') if digits == 0 else Decimal('1.' + '0' * digits)
    return str(Decimal(str(float(value))).quantize(q, rounding=ROUND_HALF_UP))


def fmt_int(value: float | int) -> str:
    return f'{int(round(value)):,}'


def fmt_signed(value: float, digits: int) -> str:
    s = r_half_up(abs(value), digits)
    sign = '-' if float(value) < -1e-12 else '+'
    return f'{sign}{s}'


def fmt_signed_3d_short(value: float) -> str:
    """Format e.g. +0.1269 -> '+.127' matching compact per-QPU column."""
    s = r_half_up(abs(value), 3)
    sign = '-' if float(value) < -1e-12 else '+'
    if s.startswith('0.'):
        s = s[1:]
    return f'{sign}{s}'


def load_json(root: Path, rel: str):
    path = root / rel
    if not path.exists():
        raise FileNotFoundError(f'Required artifact missing: {path}')
    return json.loads(path.read_bytes().decode('utf-8'))


def hellinger_fidelity(p_obs: dict[str, float], p_ideal: dict[str, float]) -> float:
    keys = set(p_obs) & set(p_ideal)
    bc = sum(math.sqrt(max(0.0, p_obs[k]) * max(0.0, p_ideal[k])) for k in keys)
    return min(1.0, max(0.0, bc * bc))


def pearson_r(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    mx = sum(xs) / float(n)
    my = sum(ys) / float(n)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return 0.0 if (dx == 0.0 or dy == 0.0) else (num / (dx * dy))


def _ranks(vals: list[float]) -> list[float]:
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    ranks = [0.0] * len(vals)
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def exact_wilcoxon(deltas: list[float]) -> tuple[int, int, float]:
    nz = [float(d) for d in deltas if abs(d) > 1e-12]
    m = len(nz)
    if m == 0:
        return 1, 1, 1.0
    abs_r = _ranks([abs(d) for d in nz])
    w_pos = sum(r for d, r in zip(nz, abs_r) if d > 0)
    w_tot = sum(abs_r)
    obs_dev = abs(w_pos - 0.5 * w_tot)
    extreme = 0
    for mask in range(1 << m):
        wp = sum(abs_r[i] for i in range(m) if (mask >> i) & 1)
        if abs(wp - 0.5 * w_tot) >= obs_dev - 1e-12:
            extreme += 1
    denom = 1 << m
    return extreme, denom, min(1.0, extreme / float(denom))


def holm_bonferroni(items: list[tuple[str, float]]) -> dict[str, float]:
    m = len(items)
    ordered = sorted(items, key=lambda kv: (kv[1], kv[0]))
    out: dict[str, float] = {}
    running_max = 0.0
    for idx, (k, p_raw) in enumerate(ordered):
        val = min(1.0, max(running_max, (m - idx) * p_raw))
        running_max = val
        out[k] = val
    return out


def yates_from_cells(c: dict[str, float]) -> dict[str, float]:
    ifc_u0 = (c['100'] + c['010']) - (c['110'] + c['000'])
    ifc_u1 = (c['101'] + c['011']) - (c['111'] + c['001'])
    ifc = 0.5 * (ifc_u0 + ifc_u1)
    ifcu = ifc_u1 - ifc_u0
    icu = 0.5 * (((c['010'] + c['001']) - (c['011'] + c['000'])) + ((c['110'] + c['101']) - (c['111'] + c['100'])))
    ifu = 0.5 * (((c['100'] + c['001']) - (c['101'] + c['000'])) + ((c['110'] + c['011']) - (c['111'] + c['010'])))
    df = 0.25 * ((c['000'] - c['100']) + (c['001'] - c['101']) + (c['010'] - c['110']) + (c['011'] - c['111']))
    dc = 0.25 * ((c['000'] - c['010']) + (c['001'] - c['011']) + (c['100'] - c['110']) + (c['101'] - c['111']))
    du = 0.25 * ((c['000'] - c['001']) + (c['010'] - c['011']) + (c['100'] - c['101']) + (c['110'] - c['111']))
    return {
        'delta_F': df, 'delta_C': dc, 'delta_U': du,
        'I_FC_U0': ifc_u0, 'I_FC_U1': ifc_u1, 'I_FC': ifc,
        'I_CU': icu, 'I_FU': ifu, 'I_FCU': ifcu,
    }


def _check_cells(table_id: str, computed_rows: list[dict], expected_rows: list[dict], keys: tuple[str, ...]) -> list[str]:
    mismatches: list[str] = []
    if len(computed_rows) != len(expected_rows):
        mismatches.append(f'{table_id}: row count {len(computed_rows)} != {len(expected_rows)}')
        return mismatches
    for idx, (comp, exp) in enumerate(zip(computed_rows, expected_rows)):
        for k in keys:
            cv = str(comp[k])
            ev = str(exp[k])
            if cv != ev:
                mismatches.append(f'{table_id} row {idx} ({exp.get(keys[0])}) col {k}: computed={cv!r} != printed={ev!r}')
    return mismatches


def _parity_sign(bitstring: str, active_qs: list[int]) -> float:
    p = 0
    for q in active_qs:
        if bitstring[9 - q] == '1':
            p ^= 1
    return -1.0 if p else 1.0


# ---------------------------------------------------------------------------
# TABLE 3: Full 2x2x2 Component Factorial & Selective-Flush Ablation
# ---------------------------------------------------------------------------

EXPECTED_TABLE_3 = [
    {'arm': 'E1: Reset-Static (Base)',   'fcu': '(0,0,0)',    'nom': '3,028', 'cx': '730', 'term_cx': '0',   'g1q': '1,748', 'dep2q': '558', 'err': '10.881', 'uns': '4,309'},
    {'arm': 'E2: Reset + Post-Fuse',     'fcu': '(0,0,1)',    'nom': '2,872', 'cx': '730', 'term_cx': '0',   'g1q': '1,032', 'dep2q': '558', 'err': '10.693', 'uns': '4,530'},
    {'arm': 'E3: Cal-Reset',             'fcu': '(0,1,0)',    'nom': '2,861', 'cx': '764', 'term_cx': '0',   'g1q': '1,464', 'dep2q': '576', 'err': '11.154', 'uns': '4,442'},
    {'arm': 'E4: Cal-Reset + Post-Fuse', 'fcu': '(0,1,1)',    'nom': '2,772', 'cx': '764', 'term_cx': '0',   'g1q': '990',   'dep2q': '576', 'err': '11.051', 'uns': '4,624'},
    {'arm': 'E5: Frame-Static',          'fcu': '(1,0,0)',    'nom': '2,664', 'cx': '639', 'term_cx': '35',  'g1q': '1,662', 'dep2q': '471', 'err': '9.507',  'uns': '3,660'},
    {'arm': 'E6b: Frame + Pre-Fuse',     'fcu': '(1,0,pre)',  'nom': '2,651', 'cx': '639', 'term_cx': '35',  'g1q': '1,598', 'dep2q': '471', 'err': '9.495',  'uns': '3,649'},
    {'arm': 'E6: Frame + Post-Fuse',     'fcu': '(1,0,1)',    'nom': '2,510', 'cx': '639', 'term_cx': '35',  'g1q': '1,014', 'dep2q': '471', 'err': '9.337',  'uns': '3,849'},
    {'arm': 'E7: Frame + Calendar',      'fcu': '(1,1,0)',    'nom': '2,179', 'cx': '649', 'term_cx': '51',  'g1q': '1,511', 'dep2q': '439', 'err': '9.502',  'uns': '3,479'},
    {'arm': 'E8: CalFrame-S',            'fcu': '(1,1,1)',    'nom': '2,091', 'cx': '649', 'term_cx': '51',  'g1q': '1,017', 'dep2q': '439', 'err': '9.391',  'uns': '3,646'},
    {'arm': 'E8 (No Selective Flush)',   'fcu': '(1,1,1)-',   'nom': '2,009', 'cx': '639', 'term_cx': '187', 'g1q': '1,026', 'dep2q': '414', 'err': '9.241',  'uns': '3,475'},
    {'arm': 'CalFrame-R (3-Snap)',       'fcu': 'Minimax',    'nom': '2,227', 'cx': '606', 'term_cx': '---', 'g1q': '1,573', 'dep2q': '395', 'err': '9.107',  'uns': '3,218'},
]


def reproduce_table_3(root: Path) -> dict:
    fac = load_json(root, FROZEN_INPUTS['factorial'])
    ana = load_json(root, FROZEN_INPUTS['hybrid_analysis'])
    pcs = fac['per_circuit']

    row_specs = [
        ('E1: Reset-Static (Base)',   '(0,0,0)',   'E1_F0_C0_U0'),
        ('E2: Reset + Post-Fuse',     '(0,0,1)',   'E2_F0_C0_U1'),
        ('E3: Cal-Reset',             '(0,1,0)',   'E3_F0_C1_U0'),
        ('E4: Cal-Reset + Post-Fuse', '(0,1,1)',   'E4_F0_C1_U1'),
        ('E5: Frame-Static',          '(1,0,0)',   'E5_F1_C0_U0'),
        ('E6b: Frame + Pre-Fuse',     '(1,0,pre)', 'E6b_F1_C0_PreFuse'),
        ('E6: Frame + Post-Fuse',     '(1,0,1)',   'E6_F1_C0_U1'),
        ('E7: Frame + Calendar',      '(1,1,0)',   'E7_F1_C1_U0'),
        ('E8: CalFrame-S',            '(1,1,1)',   'E8_F1_C1_U1'),
        ('E8 (No Selective Flush)',   '(1,1,1)-',  'E8_no_selective_flush'),
    ]
    rows = []
    for label, fcu, key in row_specs:
        nom = sum(int(pc['cells'][key]['nominal_makespan']) for pc in pcs)
        cx = sum(int(pc['cells'][key]['native_cx']) for pc in pcs)
        tcx = sum(int(pc['cells'][key]['terminal_cx']) for pc in pcs)
        g1q = sum(int(pc['cells'][key]['one_qubit_gates']) for pc in pcs)
        dep = sum(int(pc['cells'][key]['native_cx_depth']) for pc in pcs)
        err = sum(float(pc['cells'][key]['error_log_proxy']) for pc in pcs)
        uns = sum(int(pc['cells'][key]['unseen_worst_makespan']) for pc in pcs)
        rows.append({
            'arm': label, 'fcu': fcu,
            'nom': fmt_int(nom), 'cx': fmt_int(cx), 'term_cx': fmt_int(tcx),
            'g1q': fmt_int(g1q), 'dep2q': fmt_int(dep),
            'err': r_half_up(err, 3), 'uns': fmt_int(uns),
        })

    rob_tot = ana['totals']['robust_calendar_carried_frame']
    rob_tr = ana['snapshot_transfer']['robust_calendar_carried_frame']
    rows.append({
        'arm': 'CalFrame-R (3-Snap)', 'fcu': 'Minimax',
        'nom': fmt_int(rob_tot['makespan_ticks']),
        'cx': fmt_int(rob_tot['native_cx']),
        'term_cx': '---',
        'g1q': fmt_int(rob_tot['one_qubit_gates']),
        'dep2q': fmt_int(rob_tot['native_cx_depth']),
        'err': r_half_up(rob_tot['independent_error_log_proxy'], 3),
        'uns': fmt_int(rob_tr['test_worst_sum']),
    })

    fcu_map = {
        '000': 'E1_F0_C0_U0', '001': 'E2_F0_C0_U1', '010': 'E3_F0_C1_U0', '011': 'E4_F0_C1_U1',
        '100': 'E5_F1_C0_U0', '101': 'E6_F1_C0_U1', '110': 'E7_F1_C1_U0', '111': 'E8_F1_C1_U1',
    }
    secondary = {}
    for metric in ('nominal_makespan', 'native_cx', 'native_cx_depth', 'one_qubit_gates', 'error_log_proxy', 'unseen_worst_makespan'):
        cells = {code: sum(float(pc['cells'][ck][metric]) for pc in pcs) for code, ck in fcu_map.items()}
        secondary[metric] = {k: round(v, 6) for k, v in yates_from_cells(cells).items()}

    mismatches = _check_cells('Table 3', rows, EXPECTED_TABLE_3, ('arm', 'fcu', 'nom', 'cx', 'term_cx', 'g1q', 'dep2q', 'err', 'uns'))
    sec_checks = [
        ('I_FC(native_cx)', secondary['native_cx']['I_FC'], 24.0),
        ('I_FC(native_cx_depth)', secondary['native_cx_depth']['I_FC'], 50.0),
        ('I_FC(error_log_proxy)', round(secondary['error_log_proxy']['I_FC'], 3), 0.291),
        ('I_FC(unseen_worst_makespan)', secondary['unseen_worst_makespan']['I_FC'], 305.5),
        ('delta_U(one_qubit_gates)', secondary['one_qubit_gates']['delta_U'], 583.0),
        ('delta_U(unseen_worst_makespan)', secondary['unseen_worst_makespan']['delta_U'], -189.75),
        ('I_CU(nominal_makespan)', secondary['nominal_makespan']['I_CU'], -66.5),
        ('I_FU(nominal_makespan)', secondary['nominal_makespan']['I_FU'], -1.5),
    ]
    for name, got, exp in sec_checks:
        if abs(got - exp) > 1e-6:
            mismatches.append(f'Table 3 {name}: computed={got} != printed={exp}')

    return {
        'table_id': '3',
        'title': 'Full 2x2x2 component factorial and selective-flush ablation results',
        'columns': ['arm', 'fcu', 'nom', 'cx', 'term_cx', 'g1q', 'dep2q', 'err', 'uns'],
        'headers': ['Cell / Compiler Arm', '(F,C,U)', 'Nominal (t)', 'CX', 'Term. CX', '1Q (S0)', '2Q Depth', 'Err (S0)', 'Unseen (t)'],
        'rows': rows,
        'secondary_yates_effects': secondary,
        'calframe_r_terminal_cx_disaggregated': int(rob_tot['terminal_cx_total']),
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE 4: Topology-Stratified 2x2x2 Makespan Decomposition
# ---------------------------------------------------------------------------

EXPECTED_TABLE_4 = [
    {'topo': 'Line (6q, 8q)',            'e1': '886',   'e8': '570',   'saved': '316 (35.7%)', 'dF': '+216.5',  'dC': '+71.0',   'dU': '+27.0',   'ifc0': '+128.0', 'ifc1': '+134.0', 'ifc_avg': '+131.0 (+6.0)'},
    {'topo': '2D Grid (6q, 8q)',         'e1': '607',   'e8': '474',   'saved': '133 (21.9%)', 'dF': '+66.5',   'dC': '+44.5',   'dU': '+25.0',   'ifc0': '+38.0',  'ifc1': '+26.0',  'ifc_avg': '+32.0 (-12.0)'},
    {'topo': 'Honeycomb (6q, 8q)',       'e1': '743',   'e8': '473',   'saved': '270 (36.3%)', 'dF': '+120.8',  'dC': '+98.3',   'dU': '+47.8',   'ifc0': '+62.0',  'ifc1': '+75.0',  'ifc_avg': '+68.5 (+13.0)'},
    {'topo': 'Heavy-Hex (7q, 10q)',      'e1': '792',   'e8': '574',   'saved': '218 (27.5%)', 'dF': '+118.5',  'dC': '+79.0',   'dU': '+22.0',   'ifc0': '+90.0',  'ifc1': '+84.0',  'ifc_avg': '+87.0 (-6.0)'},
    {'topo': 'Aggregate (8 Circuits)',   'e1': '3,028', 'e8': '2,091', 'saved': '937 (30.9%)', 'dF': '+522.25', 'dC': '+292.75', 'dU': '+121.75', 'ifc0': '+318.0', 'ifc1': '+319.0', 'ifc_avg': '+318.5 (+1.0)'},
]


def reproduce_table_4(root: Path) -> dict:
    fac = load_json(root, FROZEN_INPUTS['factorial'])
    pcs = fac['per_circuit']
    fcu_map = {
        '000': 'E1_F0_C0_U0', '001': 'E2_F0_C0_U1', '010': 'E3_F0_C1_U0', '011': 'E4_F0_C1_U1',
        '100': 'E5_F1_C0_U0', '101': 'E6_F1_C0_U1', '110': 'E7_F1_C1_U0', '111': 'E8_F1_C1_U1',
    }
    fam_order = [
        ('line', 'Line'),
        ('grid2d', '2D Grid'),
        ('honeycomb', 'Honeycomb'),
        ('heavy_hex', 'Heavy-Hex'),
    ]
    rows = []
    for fam, display in fam_order:
        sub = [pc for pc in pcs if pc['family'] == fam]
        qs = sorted(int(pc['num_sites']) for pc in sub)
        label = f'{display} ({qs[0]}q, {qs[1]}q)'
        c = {code: sum(float(pc['cells'][ck]['nominal_makespan']) for pc in sub) for code, ck in fcu_map.items()}
        y = yates_from_cells(c)
        saved = c['000'] - c['111']
        pct = 100.0 * saved / c['000']
        rows.append({
            'topo': label,
            'e1': fmt_int(c['000']),
            'e8': fmt_int(c['111']),
            'saved': f'{fmt_int(saved)} ({r_half_up(pct, 1)}%)',
            'dF': fmt_signed(y['delta_F'], 1),
            'dC': fmt_signed(y['delta_C'], 1),
            'dU': fmt_signed(y['delta_U'], 1),
            'ifc0': fmt_signed(y['I_FC_U0'], 1),
            'ifc1': fmt_signed(y['I_FC_U1'], 1),
            'ifc_avg': f"{fmt_signed(y['I_FC'], 1)} ({fmt_signed(y['I_FCU'], 1)})",
        })

    c_all = {code: sum(float(pc['cells'][ck]['nominal_makespan']) for pc in pcs) for code, ck in fcu_map.items()}
    y_all = yates_from_cells(c_all)
    saved_all = c_all['000'] - c_all['111']
    pct_all = 100.0 * saved_all / c_all['000']
    rows.append({
        'topo': 'Aggregate (8 Circuits)',
        'e1': fmt_int(c_all['000']),
        'e8': fmt_int(c_all['111']),
        'saved': f'{fmt_int(saved_all)} ({r_half_up(pct_all, 1)}%)',
        'dF': fmt_signed(y_all['delta_F'], 2),
        'dC': fmt_signed(y_all['delta_C'], 2),
        'dU': fmt_signed(y_all['delta_U'], 2),
        'ifc0': fmt_signed(y_all['I_FC_U0'], 1),
        'ifc1': fmt_signed(y_all['I_FC_U1'], 1),
        'ifc_avg': f"{fmt_signed(y_all['I_FC'], 1)} ({fmt_signed(y_all['I_FCU'], 1)})",
    })

    mismatches = _check_cells('Table 4', rows, EXPECTED_TABLE_4, ('topo', 'e1', 'e8', 'saved', 'dF', 'dC', 'dU', 'ifc0', 'ifc1', 'ifc_avg'))
    return {
        'table_id': '4',
        'title': 'Topology-stratified 2x2x2 makespan decomposition across four coupling graphs',
        'columns': ['topo', 'e1', 'e8', 'saved', 'dF', 'dC', 'dU', 'ifc0', 'ifc1', 'ifc_avg'],
        'headers': ['Topology (2 Circ. Each)', 'E1 (000)', 'E8 (111)', 'Saved (%)', 'dF', 'dC', 'dU', 'I_FC|U=0', 'I_FC|U=1', 'Avg. I_FC (I_FCU)'],
        'rows': rows,
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE 9: Physical 10q IBM Heron r2 Hellinger Fidelity (Original 3-QPU)
# ---------------------------------------------------------------------------

EXPECTED_TABLE_9 = [
    {'arm': 'CalFrame-V',  'cont': '[O]', 'cz': '750',   'dep2q': '425',   'fez': '0.5746', 'mar': '0.6103', 'kin': '0.7907', 'pool_fh': '0.6585', 'pool_tvd': '0.3670', 'adj_fh': '0.6617'},
    {'arm': 'CalFrame-R',  'cont': '[S]', 'cz': '999',   'dep2q': '553',   'fez': '0.4845', 'mar': '0.5184', 'kin': '0.7243', 'pool_fh': '0.5757', 'pool_tvd': '0.4433', 'adj_fh': '0.5784'},
    {'arm': 'TKET-GPS',    'cont': '[O]', 'cz': '1,163', 'dep2q': '734',   'fez': '0.4477', 'mar': '0.4779', 'kin': '0.6817', 'pool_fh': '0.5357', 'pool_tvd': '0.4871', 'adj_fh': '0.5381'},
    {'arm': 'Reset-EqCPU', 'cont': '[S]', 'cz': '1,334', 'dep2q': '876',   'fez': '0.4277', 'mar': '0.4549', 'kin': '0.6579', 'pool_fh': '0.5135', 'pool_tvd': '0.5051', 'adj_fh': '0.5161'},
    {'arm': 'Rustiq+LS',   'cont': '[S]', 'cz': '2,657', 'dep2q': '1,723', 'fez': '0.2989', 'mar': '0.2846', 'kin': '0.4973', 'pool_fh': '0.3603', 'pool_tvd': '0.6555', 'adj_fh': '0.3619'},
]


def reproduce_table_9(root: Path) -> dict:
    s3 = load_json(root, FROZEN_INPUTS['summary_3qpu'])
    fs = load_json(root, FROZEN_INPUTS['finite_shot'])
    raw = load_json(root, FROZEN_INPUTS['raw_counts_3qpu'])
    man = load_json(root, FROZEN_INPUTS['preflight_manifest'])

    workloads = [w['workload_id'] for w in man['workloads']]
    ideal_by_w = {w['workload_id']: w['ideal_distribution'] for w in man['workloads']}

    arm_order = [
        ('calframe_v_open', 'CalFrame-V', '[O]'),
        ('calframe_r',      'CalFrame-R', '[S]'),
        ('tket_gps',        'TKET-GPS',   '[O]'),
        ('sr_eqcpu',        'Reset-EqCPU', '[S]'),
        ('rustiq_ls',       'Rustiq+LS',  '[S]'),
    ]

    rows = []
    max_raw_diff = 0.0
    for key, display, cont in arm_order:
        per_q_fh = {}
        all_fh = []
        all_tvd = []
        for qpu in QPUS:
            q_fhs = []
            for wid in workloads:
                cdict = raw['counts_by_qpu'][qpu][f'{wid}__{key}']
                tot = sum(cdict.values())
                p_obs = {k: v / float(tot) for k, v in cdict.items() if v > 0}
                p_id = ideal_by_w[wid]
                fh = hellinger_fidelity(p_obs, p_id)
                tv = 0.5 * sum(abs(p_obs.get(k, 0.0) - p_id.get(k, 0.0)) for k in (set(p_obs) | set(p_id)))
                q_fhs.append(fh)
                all_fh.append(fh)
                all_tvd.append(tv)
            per_q_fh[qpu] = sum(q_fhs) / len(q_fhs)
            max_raw_diff = max(max_raw_diff, abs(per_q_fh[qpu] - float(s3['per_qpu_arm_summary'][qpu][key]['mean_qpu_hellinger'])))

        fez_sum = s3['per_qpu_arm_summary']['ibm_fez'][key]
        adj = fs['bias_adjusted_arm_summary'][key]['pooled_bias_adjusted_ratio']
        rows.append({
            'arm': display,
            'cont': cont,
            'cz': fmt_int(fez_sum['total_isa_cz']),
            'dep2q': fmt_int(fez_sum['total_isa_2q_depth']),
            'fez': r_half_up(per_q_fh['ibm_fez'], 4),
            'mar': r_half_up(per_q_fh['ibm_marrakesh'], 4),
            'kin': r_half_up(per_q_fh['ibm_kingston'], 4),
            'pool_fh': r_half_up(sum(all_fh) / len(all_fh), 4),
            'pool_tvd': r_half_up(sum(all_tvd) / len(all_tvd), 4),
            'adj_fh': r_half_up(adj, 4),
        })

    mismatches = _check_cells('Table 9', rows, EXPECTED_TABLE_9, ('arm', 'cont', 'cz', 'dep2q', 'fez', 'mar', 'kin', 'pool_fh', 'pool_tvd', 'adj_fh'))
    if max_raw_diff > 1e-5:
        mismatches.append(f'Table 9 raw count vs SUMMARY_3QPU parity diff {max_raw_diff:.3e} > 1e-5')
    return {
        'table_id': '9',
        'title': 'Physical 10-qubit IBM Heron r2 Hellinger fidelity across three processors (original 3-QPU campaign)',
        'columns': ['arm', 'cont', 'cz', 'dep2q', 'fez', 'mar', 'kin', 'pool_fh', 'pool_tvd', 'adj_fh'],
        'headers': ['Compiler Arm', 'Cont.', 'CZ', '2Q Dep.', 'Fez F_H', 'Mar. F_H', 'Kin. F_H', 'Pooled F_H', 'Pooled TVD', 'Adj. F_H'],
        'rows': rows,
        'raw_count_max_diff': round(max_raw_diff, 8),
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE 10: Workload-Clustered Paired Fidelity Contrasts + Exact Holm p
# ---------------------------------------------------------------------------

EXPECTED_TABLE_10 = [
    {'contrast': 'CF-V [O] vs. TKET [O]',   'abs_ci': '+0.1228 [+0.0747,+0.1716]', 'rom_ci': '+22.92% [+12.0,+38.9]', 'mor': '+39.6%',  'icc': '0.799', 'dtvd': '+0.1201', 'wtl_p': '11/0/1 (0.001465)', 'qpus': '+.127/+.132/+.109', 'holm2': '0.002930', 'holm7': '0.005859'},
    {'contrast': 'CF-V [O] vs. Reset [S]',  'abs_ci': '+0.1450 [+0.0950,+0.1989]', 'rom_ci': '+28.24% [+16.0,+47.2]', 'mor': '+45.5%',  'icc': '0.810', 'dtvd': '+0.1382', 'wtl_p': '12/0/0 (0.000488)', 'qpus': '+.147/+.155/+.133', 'holm2': '---',      'holm7': '0.003418'},
    {'contrast': 'CF-V [O] vs. CF-R [S]',   'abs_ci': '+0.0828 [+0.0451,+0.1249]', 'rom_ci': '+14.38% [+7.2,+23.2]',  'mor': '+18.8%',  'icc': '0.803', 'dtvd': '+0.0763', 'wtl_p': '10/0/2 (0.002441)', 'qpus': '+.090/+.092/+.066', 'holm2': '---',      'holm7': '0.007324'},
    {'contrast': 'CF-V [O] vs. Rustiq [S]', 'abs_ci': '+0.2982 [+0.2454,+0.3504]', 'rom_ci': '+82.77% [+54.3,+133.8]', 'mor': '+279.6%', 'icc': '0.541', 'dtvd': '+0.2886', 'wtl_p': '12/0/0 (0.000488)', 'qpus': '+.276/+.326/+.293', 'holm2': '---',      'holm7': '0.003418'},
    {'contrast': 'CF-R [S] vs. Reset [S]',  'abs_ci': '+0.0622 [+0.0135,+0.1084]', 'rom_ci': '+12.12% [+2.3,+25.2]',  'mor': '+21.5%',  'icc': '0.787', 'dtvd': '+0.0619', 'wtl_p': '10/0/2 (0.026855)', 'qpus': '+.057/+.064/+.066', 'holm2': '0.026855', 'holm7': '0.053711'},
    {'contrast': 'CF-R [S] vs. TKET [O]',   'abs_ci': '+0.0400 [-0.0266,+0.1073]', 'rom_ci': '+7.47% [-4.4,+23.1]',   'mor': '+18.2%',  'icc': '0.818', 'dtvd': '+0.0438', 'wtl_p': '7/0/5 (0.301270)',  'qpus': '+.037/+.041/+.043', 'holm2': '---',      'holm7': '0.301270'},
    {'contrast': 'CF-R [S] vs. Rustiq [S]', 'abs_ci': '+0.2154 [+0.1692,+0.2589]', 'rom_ci': '+59.79% [+37.9,+98.2]', 'mor': '+190.3%', 'icc': '0.494', 'dtvd': '+0.2123', 'wtl_p': '12/0/0 (0.000488)', 'qpus': '+.186/+.234/+.227', 'holm2': '---',      'holm7': '0.003418'},
]


def reproduce_table_10(root: Path) -> dict:
    cl = load_json(root, FROZEN_INPUTS['clustered_stats'])
    order = [
        ('calframe_v_vs_tket_gps',   'CF-V [O] vs. TKET [O]',   True),
        ('calframe_v_vs_sr_eqcpu',   'CF-V [O] vs. Reset [S]',  False),
        ('calframe_v_vs_calframe_r', 'CF-V [O] vs. CF-R [S]',   False),
        ('calframe_v_vs_rustiq_ls',  'CF-V [O] vs. Rustiq [S]', False),
        ('calframe_r_vs_sr_eqcpu',   'CF-R [S] vs. Reset [S]',  True),
        ('calframe_r_vs_tket_gps',   'CF-R [S] vs. TKET [O]',   False),
        ('calframe_r_vs_rustiq_ls',  'CF-R [S] vs. Rustiq [S]', False),
    ]

    raw_p_all = []
    raw_p_prim2 = []
    exact_p_map = {}
    for key, _, is_primary in order:
        w_deltas = list(cl['contrasts'][key]['workload_averaged_n12_conservative']['per_workload_mean_delta'].values())
        k_num, denom, p_val = exact_wilcoxon(w_deltas)
        exact_p_map[key] = (k_num, denom, p_val)
        raw_p_all.append((key, p_val))
        if is_primary:
            raw_p_prim2.append((key, p_val))

    h2 = holm_bonferroni(raw_p_prim2)
    h7 = holm_bonferroni(raw_p_all)

    rows = []
    for key, label, is_primary in order:
        c = cl['contrasts'][key]
        pa = c['primary_estimand_abs_delta_fh']
        rom = c['secondary_estimand_ratio_of_pooled_means']
        mor = c['secondary_estimand_mean_of_paired_ratios']
        re = c['crossed_random_effects']
        tv = c['tvd_reduction']
        w12 = c['workload_averaged_n12_conservative']
        pq = c['per_qpu_stratified_n12']
        _, _, p_exact = exact_p_map[key]

        abs_ci = f"{fmt_signed(pa['mean'], 4)} [{fmt_signed(pa['workload_clustered_ci95_20k'][0], 4)},{fmt_signed(pa['workload_clustered_ci95_20k'][1], 4)}]"
        rom_ci = f"{fmt_signed(100.0 * rom['value'], 2)}% [{fmt_signed(100.0 * rom['workload_clustered_ci95_20k'][0], 1)},{fmt_signed(100.0 * rom['workload_clustered_ci95_20k'][1], 1)}]"
        qpus_str = '/'.join(fmt_signed_3d_short(pq[q]['mean_abs_delta_fh']) for q in QPUS)
        rows.append({
            'contrast': label,
            'abs_ci': abs_ci,
            'rom_ci': rom_ci,
            'mor': f"{fmt_signed(100.0 * mor['value'], 1)}%",
            'icc': r_half_up(re['icc_workload'], 3),
            'dtvd': fmt_signed(tv['mean'], 4),
            'wtl_p': f"{w12['wins']}/{w12['ties']}/{w12['losses']} ({r_half_up(p_exact, 6)})",
            'qpus': qpus_str,
            'holm2': r_half_up(h2[key], 6) if is_primary else '---',
            'holm7': r_half_up(h7[key], 6),
        })

    mismatches = _check_cells('Table 10', rows, EXPECTED_TABLE_10, ('contrast', 'abs_ci', 'rom_ci', 'mor', 'icc', 'dtvd', 'wtl_p', 'qpus', 'holm2', 'holm7'))
    return {
        'table_id': '10',
        'title': 'Workload-clustered paired fidelity contrasts across the original three-processor campaign',
        'columns': ['contrast', 'abs_ci', 'rom_ci', 'mor', 'icc', 'dtvd', 'wtl_p', 'qpus', 'holm2', 'holm7'],
        'headers': ['Paired Contrast', 'Abs. dF_H [95% CI]', 'RoM [95% CI]', 'MoR', 'ICC_W', 'dTVD', 'W/T/L (p_Wilc)', 'Fez/Mar./Kin.', 'Holm-2', 'Holm-7'],
        'rows': rows,
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE 11: Phase-Sensitive Physical Validation + 29-Term LiH Exact Shot SE
# ---------------------------------------------------------------------------

EXPECTED_TABLE_11 = [
    {'metric': 'LiH 6q (slice b)',          'scope': '{X,Y,Z} mean', 'cfv': '0.8075 (0.0813)', 'cfr': '0.7954 (0.0869)', 'tket': '0.7172 (0.1190)', 'reset': '0.7702 (0.1002)'},
    {'metric': 'H2O 8q (slice b)',          'scope': '{X,Y,Z} mean', 'cfv': '0.7783 (0.0895)', 'cfr': '0.7532 (0.0984)', 'tket': '0.7581 (0.0981)', 'reset': '0.7335 (0.1074)'},
    {'metric': 'LABS 10q (slice b)',        'scope': '{X,Y,Z} mean', 'cfv': '0.7710 (0.0662)', 'cfr': '0.6060 (0.1077)', 'tket': '0.6756 (0.1066)', 'reset': '0.5562 (0.1317)'},
    {'metric': 'X-Basis Mean',              'scope': '3 workloads',  'cfv': '0.7734 (0.1068)', 'cfr': '0.6857 (0.1097)', 'tket': '0.6858 (0.1347)', 'reset': '0.6405 (0.1282)'},
    {'metric': 'Y-Basis Mean',              'scope': '3 workloads',  'cfv': '0.7983 (0.0922)', 'cfr': '0.7061 (0.1327)', 'tket': '0.6897 (0.1419)', 'reset': '0.6588 (0.1531)'},
    {'metric': 'Z-Basis Mean',              'scope': '3 workloads',  'cfv': '0.7851 (0.0379)', 'cfr': '0.7629 (0.0506)', 'tket': '0.7756 (0.0470)', 'reset': '0.7605 (0.0580)'},
    {'metric': '9-Circuit Physical Mean',   'scope': '3w x 3b',      'cfv': '0.7856 (0.0790)', 'cfr': '0.7182 (0.0977)', 'tket': '0.7170 (0.1079)', 'reset': '0.6866 (0.1131)'},
    {'metric': 'Aer Noisy Pre-Flight Mean', 'scope': '3w x 3b',      'cfv': '0.8261 (0.0532)', 'cfr': '0.7858 (0.0693)', 'tket': '0.8015 (0.0719)', 'reset': '0.7683 (0.0711)'},
    {'metric': 'LiH 29-Term MAE / |dO|',    'scope': 'X/Y/Z',        'cfv': '0.0510 / 0.1489', 'cfr': '0.0483 / 0.1396', 'tket': '0.0681 / 0.1875', 'reset': '0.0773 / 0.2825'},
]


def _compute_lih_29term_from_counts(counts_by_arm_basis: dict[tuple[str, str], dict[str, int]], pre: dict, arms: list[str]) -> tuple[float, dict[str, dict]]:
    terms = pre['lih_29_terms']
    ideal_by_b = {b: pre['ideal_distributions'][f'lih_6q_slice_b__{b}'] for b in PHASE_BASES}
    o_exact = sum(
        float(t['coeff']) * sum(p * _parity_sign(bs, t['logical_qubits']) for bs, p in ideal_by_b[t['basis']].items())
        for t in terms
    )
    terms_by_b = {b: [t for t in terms if t['basis'] == b] for b in PHASE_BASES}
    out: dict[str, dict] = {}
    for ak in arms:
        o_hat = 0.0
        var_tot = 0.0
        term_errs = []
        for b in PHASE_BASES:
            rc = counts_by_arm_basis[(ak, b)]
            N = sum(rc.values())
            tlist = terms_by_b[b]
            vals_cnts = [(sum(float(t['coeff']) * _parity_sign(bs, t['logical_qubits']) for t in tlist), cnt) for bs, cnt in rc.items()]
            mean_b = sum(v * cnt for v, cnt in vals_cnts) / float(N)
            ss_b = sum(cnt * ((v - mean_b) ** 2) for v, cnt in vals_cnts)
            o_hat += mean_b
            var_tot += ss_b / float(N * (N - 1))
            for t in tlist:
                e_id = sum(p * _parity_sign(bs, t['logical_qubits']) for bs, p in ideal_by_b[b].items())
                e_ob = sum((cnt / float(N)) * _parity_sign(bs, t['logical_qubits']) for bs, cnt in rc.items())
                term_errs.append(abs(e_ob - e_id))
        mae29 = sum(term_errs) / len(term_errs)
        abs_do = abs(o_hat - o_exact)
        se_val = math.sqrt(var_tot)
        out[ak] = {
            'O_hat': round(o_hat, 6),
            'O_hat_fmt': fmt_signed(o_hat, 4),
            'cov_aware_shot_se': round(se_val, 6),
            'cov_aware_shot_se_fmt': r_half_up(se_val, 4),
            'abs_delta_O': round(abs_do, 6),
            'abs_delta_O_fmt': r_half_up(abs_do, 4),
            'pauli_29term_mae': round(mae29, 6),
            'pauli_29term_mae_fmt': r_half_up(mae29, 4),
        }
    return o_exact, out


def reproduce_table_11(root: Path) -> dict:
    qres = load_json(root, FROZEN_INPUTS['phase_results'])
    pre = load_json(root, FROZEN_INPUTS['phase_preflight'])

    q_recs = qres['qpu_records']
    a_recs = pre['aer_records']
    arm_cols = [('calframe_v_open', 'cfv'), ('calframe_r', 'cfr'), ('tket_gps', 'tket'), ('sr_eqcpu', 'reset')]

    raw_fh_map: dict[tuple[str, str, str], float] = {}
    max_phase_raw_diff = 0.0
    for r in q_recs:
        wid, ak, b = r['workload_id'], r['arm'], r['basis']
        rc = qres['raw_counts'][f'{wid}__{ak}__{b}']
        tot = sum(rc.values())
        p_obs = {k: v / float(tot) for k, v in rc.items() if v > 0}
        p_id = pre['ideal_distributions'][f'{wid}__{b}']
        fh = hellinger_fidelity(p_obs, p_id)
        raw_fh_map[(wid, ak, b)] = fh
        max_phase_raw_diff = max(max_phase_raw_diff, abs(fh - float(r['hellinger_fidelity'])))

    def mean_pair_phys(pred):
        sub = [r for r in q_recs if pred(r)]
        fh = sum(raw_fh_map[(r['workload_id'], r['arm'], r['basis'])] for r in sub) / len(sub)
        mae = sum(float(r['observable_mae_1_2body']) for r in sub) / len(sub)
        return f'{r_half_up(fh, 4)} ({r_half_up(mae, 4)})'

    def mean_pair_aer(pred):
        sub = [r for r in a_recs if pred(r)]
        fh = sum(float(r['hellinger_fidelity']) for r in sub) / len(sub)
        mae = sum(float(r['observable_mae_1_2body']) for r in sub) / len(sub)
        return f'{r_half_up(fh, 4)} ({r_half_up(mae, 4)})'

    rows = []
    for wid, label in (('lih_6q_slice_b', 'LiH 6q (slice b)'), ('h2o_8q_slice_b', 'H2O 8q (slice b)'), ('labs_10q_slice_b', 'LABS 10q (slice b)')):
        row = {'metric': label, 'scope': '{X,Y,Z} mean'}
        for ak, ck in arm_cols:
            row[ck] = mean_pair_phys(lambda r, w=wid, a=ak: r['workload_id'] == w and r['arm'] == a)
        rows.append(row)

    for b in PHASE_BASES:
        row = {'metric': f'{b}-Basis Mean', 'scope': '3 workloads'}
        for ak, ck in arm_cols:
            row[ck] = mean_pair_phys(lambda r, bb=b, a=ak: r['basis'] == bb and r['arm'] == a)
        rows.append(row)

    row_phys = {'metric': '9-Circuit Physical Mean', 'scope': '3w x 3b'}
    row_aer = {'metric': 'Aer Noisy Pre-Flight Mean', 'scope': '3w x 3b'}
    for ak, ck in arm_cols:
        row_phys[ck] = mean_pair_phys(lambda r, a=ak: r['arm'] == a)
        row_aer[ck] = mean_pair_aer(lambda r, a=ak: r['arm'] == a)
    rows.extend([row_phys, row_aer])

    counts_map = {
        (ak, b): qres['raw_counts'][f'lih_6q_slice_b__{ak}__{b}']
        for ak, _ in arm_cols for b in PHASE_BASES
    }
    o_exact, lih_shot_se = _compute_lih_29term_from_counts(counts_map, pre, [ak for ak, _ in arm_cols])

    row_lih = {'metric': 'LiH 29-Term MAE / |dO|', 'scope': 'X/Y/Z'}
    for ak, ck in arm_cols:
        row_lih[ck] = f"{lih_shot_se[ak]['pauli_29term_mae_fmt']} / {lih_shot_se[ak]['abs_delta_O_fmt']}"
    rows.append(row_lih)

    mismatches = _check_cells('Table 11', rows, EXPECTED_TABLE_11, ('metric', 'scope', 'cfv', 'cfr', 'tket', 'reset'))
    if max_phase_raw_diff > 1e-5:
        mismatches.append(f'Table 11 raw count parity diff {max_phase_raw_diff:.3e} > 1e-5')
    expected_o_hat_fmt = {
        'calframe_v_open': '+0.2397',
        'calframe_r': '+0.2305',
        'tket_gps': '-0.0967',
        'sr_eqcpu': '-0.1917',
    }
    for ak, exp_fmt in expected_o_hat_fmt.items():
        if lih_shot_se[ak]['O_hat_fmt'] != exp_fmt:
            mismatches.append(f'Table 11 LiH O_hat_fmt[{ak}]: {lih_shot_se[ak]["O_hat_fmt"]} != {exp_fmt}')

    return {
        'table_id': '11',
        'title': 'Phase-sensitive physical validation by workload family and measurement basis (original IBM Fez run)',
        'columns': ['metric', 'scope', 'cfv', 'cfr', 'tket', 'reset'],
        'headers': ['Workload / Basis Metric', 'Scope', 'CalFrame-V [O]', 'CalFrame-R [S]', 'TKET-GPS [O]', 'Reset-EqCPU [S]'],
        'rows': rows,
        'raw_count_max_diff': round(max_phase_raw_diff, 8),
        'lih_29term_exact_O': round(o_exact, 6),
        'lih_29term_shot_se': lih_shot_se,
        'n3_workload_min_wilcoxon_p': 0.25,
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE v6_z: V6 Counterbalanced Interleaved 2-Chip Z-Basis Repeat
# ---------------------------------------------------------------------------

EXPECTED_V6_Z = [
    {'arm': 'CalFrame-V [O]',  'fez': '0.5323', 'kin': '0.7494', 'pool_fh': '0.6408', 'pool_tvd': '0.3835', 'v3_pool': '0.6826', 'shift': '-0.0418'},
    {'arm': 'CalFrame-R [S]',  'fez': '0.4592', 'kin': '0.6789', 'pool_fh': '0.5691', 'pool_tvd': '0.4519', 'v3_pool': '0.6044', 'shift': '-0.0353'},
    {'arm': 'TKET-GPS [O]',    'fez': '0.4093', 'kin': '0.6315', 'pool_fh': '0.5204', 'pool_tvd': '0.5002', 'v3_pool': '0.5647', 'shift': '-0.0443'},
    {'arm': 'Reset-EqCPU [S]', 'fez': '0.4144', 'kin': '0.6132', 'pool_fh': '0.5138', 'pool_tvd': '0.5075', 'v3_pool': '0.5428', 'shift': '-0.0290'},
    {'arm': 'Rustiq+LS [S]',   'fez': '0.2652', 'kin': '0.4470', 'pool_fh': '0.3561', 'pool_tvd': '0.6591', 'v3_pool': '0.3981', 'shift': '-0.0420'},
]


def _recompute_v6_z_metrics(root: Path):
    rc = load_json(root, FROZEN_INPUTS['v6_raw_counts'])
    res = load_json(root, FROZEN_INPUTS['v6_results'])
    man = load_json(root, FROZEN_INPUTS['preflight_manifest'])
    ideal_by_w = {w['workload_id']: w['ideal_distribution'] for w in man['workloads']}
    workloads = [w['workload_id'] for w in man['workloads']]

    job_map = {
        'ibm_fez': 'job1_fez_z_interleaved',
        'ibm_kingston': 'job2_kingston_z_counterbalanced',
    }
    fh_map: dict[tuple[str, str, str], float] = {}
    tvd_map: dict[tuple[str, str, str], float] = {}
    order_recs: dict[str, list[dict]] = {}
    for qpu, jname in job_map.items():
        recs = rc['jobs'][jname]['execution_order_records']
        order_recs[qpu] = recs
        for r in recs:
            wid, ak = r['workload_id'], r['arm']
            cdict = r['counts']
            tot = sum(cdict.values())
            p_obs = {k: v / float(tot) for k, v in cdict.items() if v > 0}
            p_id = ideal_by_w[wid]
            fh_map[(qpu, wid, ak)] = hellinger_fidelity(p_obs, p_id)
            tvd_map[(qpu, wid, ak)] = 0.5 * sum(abs(p_obs.get(k, 0.0) - p_id.get(k, 0.0)) for k in (set(p_obs) | set(p_id)))

    return rc, res, workloads, fh_map, tvd_map, order_recs


def reproduce_v6_z(root: Path) -> dict:
    _, res, workloads, fh_map, tvd_map, order_recs = _recompute_v6_z_metrics(root)
    arm_order = [
        ('calframe_v_open', 'CalFrame-V [O]'),
        ('calframe_r',      'CalFrame-R [S]'),
        ('tket_gps',        'TKET-GPS [O]'),
        ('sr_eqcpu',        'Reset-EqCPU [S]'),
        ('rustiq_ls',       'Rustiq+LS [S]'),
    ]

    rows = []
    max_raw_diff = 0.0
    mismatches: list[str] = []
    arm_sum = res['z_basis_interleaved']['arm_summary']
    for key, display in arm_order:
        fez_fh = sum(fh_map[('ibm_fez', w, key)] for w in workloads) / len(workloads)
        kin_fh = sum(fh_map[('ibm_kingston', w, key)] for w in workloads) / len(workloads)
        pool_fh = 0.5 * (fez_fh + kin_fh)
        pool_tvd = sum(tvd_map[(q, w, key)] for q in V6_QPUS for w in workloads) / (2 * len(workloads))
        v3_pool = float(arm_sum[key]['v3_original_2chip_mean_fh'])
        shift = pool_fh - v3_pool

        max_raw_diff = max(
            max_raw_diff,
            abs(fez_fh - float(arm_sum[key]['per_qpu_mean_fh']['ibm_fez'])),
            abs(kin_fh - float(arm_sum[key]['per_qpu_mean_fh']['ibm_kingston'])),
            abs(pool_fh - float(arm_sum[key]['pooled_2chip_mean_fh'])),
            abs(pool_tvd - float(arm_sum[key]['pooled_2chip_mean_qpu_tvd'])),
        )
        rows.append({
            'arm': display,
            'fez': r_half_up(fez_fh, 4),
            'kin': r_half_up(kin_fh, 4),
            'pool_fh': r_half_up(pool_fh, 4),
            'pool_tvd': r_half_up(pool_tvd, 4),
            'v3_pool': r_half_up(v3_pool, 4),
            'shift': fmt_signed(shift, 4),
        })

    # Verify exact counterbalanced schedule balance & two-way residual batch-index Pearson r
    pos_by_qpu: dict[str, dict[str, int]] = {}
    all_idx: list[float] = []
    all_res: list[float] = []
    drift_r_by_qpu: dict[str, float] = {}
    for qpu in V6_QPUS:
        recs = order_recs[qpu]
        pos_by_qpu[qpu] = {r['circuit_id']: int(r['batch_index']) for r in recs}
        by_arm_global: dict[str, list[int]] = {}
        by_arm_block: dict[str, list[int]] = {}
        vals = []
        for r in recs:
            bidx = int(r['batch_index'])
            ak = r['arm']
            by_arm_global.setdefault(ak, []).append(bidx)
            by_arm_block.setdefault(ak, []).append((bidx % 5) + 1)
            vals.append((float(bidx), r['workload_id'], ak, fh_map[(qpu, r['workload_id'], ak)]))
        for ak, idxs in by_arm_global.items():
            if abs(sum(idxs) / len(idxs) - 29.5) > 1e-9:
                mismatches.append(f'v6_z {qpu} {ak} global batch mean != 29.5')
        for ak, slots in by_arm_block.items():
            if abs(sum(slots) / len(slots) - 3.0) > 1e-9:
                mismatches.append(f'v6_z {qpu} {ak} within-block mean != 3.0')
        grand = sum(v[3] for v in vals) / len(vals)
        mw = {w: sum(v[3] for v in vals if v[1] == w) / 5.0 for w in workloads}
        ma = {ak: sum(v[3] for v in vals if v[2] == ak) / 12.0 for ak, _ in arm_order}
        xs = [v[0] for v in vals]
        rs = [v[3] - mw[v[1]] - ma[v[2]] + grand for v in vals]
        all_idx.extend(xs)
        all_res.extend(rs)
        drift_r_by_qpu[qpu] = pearson_r(xs, rs)
        exp_r = float(res['order_invariance_and_drift']['per_qpu'][qpu]['twoway_residual_vs_batch_index_0_59']['pearson_r'])
        if abs(drift_r_by_qpu[qpu] - exp_r) > 1e-5:
            mismatches.append(f'v6_z {qpu} drift pearson_r mismatch: {drift_r_by_qpu[qpu]:.6f} != {exp_r:.6f}')

    for cid, p_fez in pos_by_qpu['ibm_fez'].items():
        if p_fez + pos_by_qpu['ibm_kingston'][cid] != 59:
            mismatches.append(f'v6_z cross-chip counterbalance broken for {cid}')

    pooled_drift_r = pearson_r(all_idx, all_res)
    exp_pool_r = float(res['order_invariance_and_drift']['pooled_2chip_120']['twoway_residual_vs_batch_index_0_59']['pearson_r'])
    if abs(pooled_drift_r - exp_pool_r) > 1e-5:
        mismatches.append(f'v6_z pooled drift pearson_r mismatch: {pooled_drift_r:.6f} != {exp_pool_r:.6f}')

    mismatches.extend(_check_cells('Table v6_z', rows, EXPECTED_V6_Z, ('arm', 'fez', 'kin', 'pool_fh', 'pool_tvd', 'v3_pool', 'shift')))
    if max_raw_diff > 1e-5:
        mismatches.append(f'Table v6_z raw count parity diff {max_raw_diff:.3e} > 1e-5')

    return {
        'table_id': 'v6_z',
        'title': 'Counterbalanced interleaved 10-qubit IBM Heron r2 repeat (ibm_fez and held-out ibm_kingston)',
        'columns': ['arm', 'fez', 'kin', 'pool_fh', 'pool_tvd', 'v3_pool', 'shift'],
        'headers': ['Compiler Arm', 'V6 Fez F_H', 'V6 Kin. F_H', 'V6 2-Chip F_H', 'V6 2-Chip TVD', 'V3 2-Chip F_H', 'V6 - V3'],
        'rows': rows,
        'raw_count_max_diff': round(max_raw_diff, 8),
        'drift_residual_pearson_r': {
            'ibm_fez': round(drift_r_by_qpu['ibm_fez'], 6),
            'ibm_kingston': round(drift_r_by_qpu['ibm_kingston'], 6),
            'pooled_120': round(pooled_drift_r, 6),
        },
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE v6_contrasts: V6 Interleaved Paired Contrasts + Exact Holm-2 / Holm-7
# ---------------------------------------------------------------------------

EXPECTED_V6_CONTRASTS = [
    {'contrast': 'CF-V [O] vs. TKET [O]',   'abs_ci': '+0.1204 [+0.0730,+0.1698]', 'rom': '+23.14%', 'wtl_p': '10/0/2 (0.002441)', 'holm2': '0.004883', 'holm7': '0.009766', 'fez_kin': '+.123/+.118', 'v3_2chip': '+0.1180'},
    {'contrast': 'CF-R [S] vs. Reset [S]',  'abs_ci': '+0.0552 [+0.0093,+0.1009]', 'rom': '+10.75%', 'wtl_p': '9/0/3 (0.052246)',  'holm2': '0.052246', 'holm7': '0.104492', 'fez_kin': '+.045/+.066', 'v3_2chip': '+0.0616'},
    {'contrast': 'CF-V [O] vs. Reset [S]',  'abs_ci': '+0.1270 [+0.0763,+0.1802]', 'rom': '+24.72%', 'wtl_p': '12/0/0 (0.000488)', 'holm2': '---',      'holm7': '0.003418', 'fez_kin': '+.118/+.136', 'v3_2chip': '+0.1398'},
    {'contrast': 'CF-V [O] vs. CF-R [S]',   'abs_ci': '+0.0718 [+0.0356,+0.1118]', 'rom': '+12.61%', 'wtl_p': '10/0/2 (0.002441)', 'holm2': '---',      'holm7': '0.009766', 'fez_kin': '+.073/+.070', 'v3_2chip': '+0.0782'},
    {'contrast': 'CF-V [O] vs. Rustiq [S]', 'abs_ci': '+0.2847 [+0.2199,+0.3494]', 'rom': '+79.95%', 'wtl_p': '12/0/0 (0.000488)', 'holm2': '---',      'holm7': '0.003418', 'fez_kin': '+.267/+.302', 'v3_2chip': '+0.2845'},
    {'contrast': 'CF-R [S] vs. TKET [O]',   'abs_ci': '+0.0487 [-0.0100,+0.1089]', 'rom': '+9.35%',  'wtl_p': '8/0/4 (0.203613)',  'holm2': '---',      'holm7': '0.203613', 'fez_kin': '+.050/+.047', 'v3_2chip': '+0.0397'},
    {'contrast': 'CF-R [S] vs. Rustiq [S]', 'abs_ci': '+0.2130 [+0.1628,+0.2621]', 'rom': '+59.80%', 'wtl_p': '12/0/0 (0.000488)', 'holm2': '---',      'holm7': '0.003418', 'fez_kin': '+.194/+.232', 'v3_2chip': '+0.2063'},
]


def reproduce_v6_contrasts(root: Path) -> dict:
    _, res, workloads, fh_map, _, _ = _recompute_v6_z_metrics(root)
    order = [
        ('calframe_v_vs_tket_gps',   'calframe_v_open', 'tket_gps',   'CF-V [O] vs. TKET [O]',   True),
        ('calframe_r_vs_sr_eqcpu',   'calframe_r',      'sr_eqcpu',   'CF-R [S] vs. Reset [S]',  True),
        ('calframe_v_vs_sr_eqcpu',   'calframe_v_open', 'sr_eqcpu',   'CF-V [O] vs. Reset [S]',  False),
        ('calframe_v_vs_calframe_r', 'calframe_v_open', 'calframe_r', 'CF-V [O] vs. CF-R [S]',   False),
        ('calframe_v_vs_rustiq_ls',  'calframe_v_open', 'rustiq_ls',  'CF-V [O] vs. Rustiq [S]', False),
        ('calframe_r_vs_tket_gps',   'calframe_r',      'tket_gps',   'CF-R [S] vs. TKET [O]',   False),
        ('calframe_r_vs_rustiq_ls',  'calframe_r',      'rustiq_ls',  'CF-R [S] vs. Rustiq [S]', False),
    ]

    raw_p_all = []
    raw_p_prim2 = []
    computed_map = {}
    for key, cand, ref, _, is_primary in order:
        w_deltas = [
            0.5 * ((fh_map[('ibm_fez', w, cand)] - fh_map[('ibm_fez', w, ref)]) + (fh_map[('ibm_kingston', w, cand)] - fh_map[('ibm_kingston', w, ref)]))
            for w in workloads
        ]
        fez_d = sum(fh_map[('ibm_fez', w, cand)] - fh_map[('ibm_fez', w, ref)] for w in workloads) / len(workloads)
        kin_d = sum(fh_map[('ibm_kingston', w, cand)] - fh_map[('ibm_kingston', w, ref)] for w in workloads) / len(workloads)
        mean_d = sum(w_deltas) / len(w_deltas)
        cand_mean = sum(fh_map[(q, w, cand)] for q in V6_QPUS for w in workloads) / (2 * len(workloads))
        ref_mean = sum(fh_map[(q, w, ref)] for q in V6_QPUS for w in workloads) / (2 * len(workloads))
        rom_pct = 100.0 * (cand_mean - ref_mean) / ref_mean
        wins = sum(1 for d in w_deltas if d > 1e-12)
        ties = sum(1 for d in w_deltas if abs(d) <= 1e-12)
        losses = sum(1 for d in w_deltas if d < -1e-12)
        k_num, denom, p_val = exact_wilcoxon(w_deltas)
        computed_map[key] = (mean_d, rom_pct, wins, ties, losses, k_num, denom, p_val, fez_d, kin_d)
        raw_p_all.append((key, p_val))
        if is_primary:
            raw_p_prim2.append((key, p_val))

    h2 = holm_bonferroni(raw_p_prim2)
    h7 = holm_bonferroni(raw_p_all)

    rows = []
    mismatches: list[str] = []
    for key, _, _, label, is_primary in order:
        c = res['z_basis_interleaved']['contrasts'][key]
        pa = c['primary_estimand_abs_delta_fh']
        mean_d, rom_pct, wins, ties, losses, _, _, p_exact, fez_d, kin_d = computed_map[key]
        if abs(mean_d - float(pa['mean'])) > 1e-5:
            mismatches.append(f'v6_contrasts {key} raw delta mismatch: {mean_d:.6f} != {pa["mean"]:.6f}')
        abs_ci = f"{fmt_signed(pa['mean'], 4)} [{fmt_signed(pa['workload_clustered_ci95_20k'][0], 4)},{fmt_signed(pa['workload_clustered_ci95_20k'][1], 4)}]"
        rows.append({
            'contrast': label,
            'abs_ci': abs_ci,
            'rom': f'{fmt_signed(rom_pct, 2)}%',
            'wtl_p': f'{wins}/{ties}/{losses} ({r_half_up(p_exact, 6)})',
            'holm2': r_half_up(h2[key], 6) if is_primary else '---',
            'holm7': r_half_up(h7[key], 6),
            'fez_kin': f'{fmt_signed_3d_short(fez_d)}/{fmt_signed_3d_short(kin_d)}',
            'v3_2chip': fmt_signed(float(c['v3_vs_v6_stability_2chip']['v3_original_2chip_mean_delta_fh']), 4),
        })

    mismatches.extend(_check_cells('Table v6_contrasts', rows, EXPECTED_V6_CONTRASTS, ('contrast', 'abs_ci', 'rom', 'wtl_p', 'holm2', 'holm7', 'fez_kin', 'v3_2chip')))
    return {
        'table_id': 'v6_contrasts',
        'title': 'V6 interleaved workload-clustered paired contrasts (ibm_fez and held-out ibm_kingston, n=12 workloads)',
        'columns': ['contrast', 'abs_ci', 'rom', 'wtl_p', 'holm2', 'holm7', 'fez_kin', 'v3_2chip'],
        'headers': ['Paired Contrast', 'V6 Abs. dF_H [95% CI]', 'RoM', 'W/T/L (p_Wilc)', 'Holm-2', 'Holm-7', 'Fez/Kin.', 'V3 2-Chip'],
        'rows': rows,
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# TABLE v6_phase: V6 Randomized-Order {X,Y,Z} & 29-Term LiH Repeat (ibm_fez)
# ---------------------------------------------------------------------------

EXPECTED_V6_PHASE = [
    {'arm': 'CalFrame-V [O]',  'mean_fh': '0.7638', 'fh_x': '0.7421', 'fh_y': '0.7633', 'fh_z': '0.7860', 'mae_12': '0.0880', 'lih_mae': '0.0511', 'lih_o_se': '+0.0713 +/- 0.0730', 'lih_do': '0.0195'},
    {'arm': 'CalFrame-R [S]',  'mean_fh': '0.6891', 'fh_x': '0.6232', 'fh_y': '0.6902', 'fh_z': '0.7538', 'mae_12': '0.1084', 'lih_mae': '0.0520', 'lih_o_se': '+0.0901 +/- 0.0695', 'lih_do': '0.0007'},
    {'arm': 'TKET-GPS [O]',    'mean_fh': '0.6997', 'fh_x': '0.6559', 'fh_y': '0.6776', 'fh_z': '0.7654', 'mae_12': '0.1157', 'lih_mae': '0.0751', 'lih_o_se': '-0.1375 +/- 0.0722', 'lih_do': '0.2283'},
    {'arm': 'Reset-EqCPU [S]', 'mean_fh': '0.6656', 'fh_x': '0.5970', 'fh_y': '0.6617', 'fh_z': '0.7380', 'mae_12': '0.1138', 'lih_mae': '0.0736', 'lih_o_se': '+0.0369 +/- 0.0711', 'lih_do': '0.0540'},
]


def reproduce_v6_phase(root: Path) -> dict:
    rc = load_json(root, FROZEN_INPUTS['v6_raw_counts'])
    res = load_json(root, FROZEN_INPUTS['v6_results'])
    pre = load_json(root, FROZEN_INPUTS['phase_preflight'])

    recs = rc['jobs']['job3_fez_phase_interleaved']['execution_order_records']
    mismatches: list[str] = []

    # Independently verify randomized interleaving constraints (0 adjacent repeats)
    for i in range(1, len(recs)):
        if recs[i]['workload_id'] == recs[i - 1]['workload_id']:
            mismatches.append(f'v6_phase adjacent same workload at index {i}')
        if recs[i]['arm'] == recs[i - 1]['arm']:
            mismatches.append(f'v6_phase adjacent same arm at index {i}')
        if recs[i]['basis'] == recs[i - 1]['basis']:
            mismatches.append(f'v6_phase adjacent same basis at index {i}')

    # Recompute exact 36-circuit F_H directly from raw bitstrings
    fh_by_key: dict[tuple[str, str, str], float] = {}
    counts_by_arm_basis: dict[tuple[str, str], dict[str, int]] = {}
    for r in recs:
        wid, ak, b = r['workload_id'], r['arm'], r['basis']
        cdict = r['counts']
        tot = sum(cdict.values())
        p_obs = {k: v / float(tot) for k, v in cdict.items() if v > 0}
        p_id = pre['ideal_distributions'][f'{wid}__{b}']
        fh_by_key[(wid, ak, b)] = hellinger_fidelity(p_obs, p_id)
        if wid == 'lih_6q_slice_b':
            counts_by_arm_basis[(ak, b)] = cdict

    arm_order = [
        ('calframe_v_open', 'CalFrame-V [O]'),
        ('calframe_r',      'CalFrame-R [S]'),
        ('tket_gps',        'TKET-GPS [O]'),
        ('sr_eqcpu',        'Reset-EqCPU [S]'),
    ]
    o_exact, lih_shot_se = _compute_lih_29term_from_counts(counts_by_arm_basis, pre, [ak for ak, _ in arm_order])

    ps_arm_sum = res['phase_sensitive_interleaved']['arm_summary']
    lih_reported = res['lih_29term_synthetic_observable']['arm_summaries']
    max_raw_diff = 0.0
    rows = []
    for ak, display in arm_order:
        fh_b = {b: sum(fh_by_key[(w, ak, b)] for w in PHASE_WORKLOADS) / len(PHASE_WORKLOADS) for b in PHASE_BASES}
        mean_fh = sum(fh_b.values()) / 3.0
        mae_12 = float(ps_arm_sum[ak]['mean_observable_mae'])
        max_raw_diff = max(
            max_raw_diff,
            abs(mean_fh - float(ps_arm_sum[ak]['mean_fh_all_9'])),
            abs(fh_b['X'] - float(ps_arm_sum[ak]['mean_fh_X'])),
            abs(fh_b['Y'] - float(ps_arm_sum[ak]['mean_fh_Y'])),
            abs(fh_b['Z'] - float(ps_arm_sum[ak]['mean_fh_Z'])),
            abs(lih_shot_se[ak]['pauli_29term_mae'] - float(lih_reported[ak]['physical_29term_pauli_mae'])),
            abs(lih_shot_se[ak]['O_hat'] - float(lih_reported[ak]['physical_O_hat'])),
            abs(lih_shot_se[ak]['cov_aware_shot_se'] - float(lih_reported[ak]['physical_cov_aware_se'])),
        )
        rows.append({
            'arm': display,
            'mean_fh': r_half_up(mean_fh, 4),
            'fh_x': r_half_up(fh_b['X'], 4),
            'fh_y': r_half_up(fh_b['Y'], 4),
            'fh_z': r_half_up(fh_b['Z'], 4),
            'mae_12': r_half_up(mae_12, 4),
            'lih_mae': lih_shot_se[ak]['pauli_29term_mae_fmt'],
            'lih_o_se': f"{lih_shot_se[ak]['O_hat_fmt']} +/- {lih_shot_se[ak]['cov_aware_shot_se_fmt']}",
            'lih_do': lih_shot_se[ak]['abs_delta_O_fmt'],
        })

    mismatches.extend(_check_cells('Table v6_phase', rows, EXPECTED_V6_PHASE, ('arm', 'mean_fh', 'fh_x', 'fh_y', 'fh_z', 'mae_12', 'lih_mae', 'lih_o_se', 'lih_do')))
    if max_raw_diff > 1e-5:
        mismatches.append(f'Table v6_phase raw count parity diff {max_raw_diff:.3e} > 1e-5')

    return {
        'table_id': 'v6_phase',
        'title': 'V6 randomized-order phase-sensitive {X,Y,Z} and 29-term synthetic-weight LiH repeat (ibm_fez, 3w x 3b)',
        'columns': ['arm', 'mean_fh', 'fh_x', 'fh_y', 'fh_z', 'mae_12', 'lih_mae', 'lih_o_se', 'lih_do'],
        'headers': ['Compiler Arm', '3-Basis F_H', 'X F_H', 'Y F_H', 'Z F_H', '1/2-Body MAE', 'LiH 29t MAE', 'LiH O_hat +/- SE', '|dO|'],
        'rows': rows,
        'raw_count_max_diff': round(max_raw_diff, 8),
        'lih_29term_exact_O': round(o_exact, 6),
        'lih_29term_shot_se': lih_shot_se,
        'mismatches': mismatches,
    }


# ---------------------------------------------------------------------------
# Rendering & CLI Entrypoint
# ---------------------------------------------------------------------------

def render_markdown(tables: list[dict]) -> str:
    lines = ['# CalFrame Scientific Reports Archive — Deterministic Table Verification Report', '']
    total_mm = sum(len(t['mismatches']) for t in tables)
    lines.append(f'- **Tables Verified:** `{[t["table_id"] for t in tables]}`')
    lines.append(f'- **Total Cell Mismatches:** `{total_mm}` ({"PASS" if total_mm == 0 else "FAIL"})')
    lines.append('')
    for t in tables:
        lines.append(f"## Table {t['table_id']}: {t['title']}")
        lines.append('')
        lines.append('| ' + ' | '.join(t['headers']) + ' |')
        lines.append('|' + '|'.join('---' for _ in t['headers']) + '|')
        for r in t['rows']:
            lines.append('| ' + ' | '.join(str(r[c]) for c in t['columns']) + ' |')
        lines.append('')
        if t['table_id'] == '11':
            se = t['lih_29term_shot_se']
            lines.append(
                f"_LiH 29-term single-axis synthetic-weight observable (`O_exact = {t['lih_29term_exact_O']:.6f}`, weights `c_j = (-1)^j / wt`):_ "
                f"CF-V `{se['calframe_v_open']['O_hat_fmt']} +/- {se['calframe_v_open']['cov_aware_shot_se_fmt']}`, "
                f"CF-R `{se['calframe_r']['O_hat_fmt']} +/- {se['calframe_r']['cov_aware_shot_se_fmt']}`, "
                f"TKET `{se['tket_gps']['O_hat_fmt']} +/- {se['tket_gps']['cov_aware_shot_se_fmt']}`, "
                f"Reset `{se['sr_eqcpu']['O_hat_fmt']} +/- {se['sr_eqcpu']['cov_aware_shot_se_fmt']}`."
            )
            lines.append('')
        elif t['table_id'] == 'v6_z':
            dr = t['drift_residual_pearson_r']
            lines.append(
                f"_Two-way fidelity residual vs. batch index (`0..59`):_ "
                f"`ibm_fez` `r = {dr['ibm_fez']:+.4f}`, held-out `ibm_kingston` `r = {dr['ibm_kingston']:+.4f}`, "
                f"pooled 2-chip (`n=120`) `r = {dr['pooled_120']:+.4f}`."
            )
            lines.append('')
    return '\n'.join(lines) + '\n'


def main(argv: list[str] | None = None) -> int:
    dispatch = {
        '3': reproduce_table_3,
        '4': reproduce_table_4,
        '9': reproduce_table_9,
        '10': reproduce_table_10,
        '11': reproduce_table_11,
        'v6_z': reproduce_v6_z,
        'v6_contrasts': reproduce_v6_contrasts,
        'v6_phase': reproduce_v6_phase,
    }
    parser = argparse.ArgumentParser(
        description='Deterministically reproduce and verify CalFrame V1-V6 benchmark and QPU tables from data/ JSONs.'
    )
    parser.add_argument(
        '--artifact-root', '--repo-root', dest='artifact_root', type=Path, default=ARTIFACT_ROOT,
        help='Archive root directory containing data/.',
    )
    parser.add_argument(
        '--tables', nargs='+', type=str, default=list(dispatch.keys()), choices=list(dispatch.keys()),
        help='Table IDs to reproduce and verify.',
    )
    parser.add_argument('--markdown', action='store_true', help='Print verified tables in GitHub-flavored Markdown.')
    parser.add_argument('--json', action='store_true', help='Print structured JSON output.')
    parser.add_argument('--check-only', action='store_true', help='Print concise PASS/FAIL verification summary only.')
    args = parser.parse_args(argv)

    results = [dispatch[t](args.artifact_root) for t in args.tables]
    all_mismatches = [m for r in results for m in r['mismatches']]

    if args.json:
        print(json.dumps({
            'verified': len(all_mismatches) == 0,
            'total_mismatches': len(all_mismatches),
            'mismatches': all_mismatches,
            'tables': results,
        }, indent=2, sort_keys=True))
    elif args.check_only:
        status = 'PASS' if not all_mismatches else 'FAIL'
        print(f'[{status}] Tables {args.tables}: {len(all_mismatches)} mismatches across {sum(len(r["rows"]) for r in results)} rows.')
        for m in all_mismatches:
            print(f'  MISMATCH: {m}', file=sys.stderr)
    else:
        print(render_markdown(results), end='')
        if all_mismatches:
            for m in all_mismatches:
                print(f'MISMATCH: {m}', file=sys.stderr)

    return 0 if not all_mismatches else 1


if __name__ == '__main__':
    raise SystemExit(main())
