# CalFrame — Scientific Reports Reproducibility Results Archive

**Manuscript:** *CalFrame: Calendar-Aware Carried Clifford-Frame Synthesis for Pauli Circuits under Superconducting Hardware Heterogeneity*  
**Authors:** Sourodeep Kundu, J. Vijayashree\*, and J. Jayashree  
**Affiliation:** School of Computer Science and Engineering (SCOPE), Vellore Institute of Technology, Vellore, Tamil Nadu, India  
**Correspondence:** J. Vijayashree (\*corresponding author)  
**Target Venue:** *Scientific Reports* (Springer Nature)  
**Archive Scope:** Public results-only reproducibility dataset and zero-dependency Python verification scripts (zero compiler source code)

---

## 1. Overview and Experimental Scope Boundary

This standalone repository archives the sanitized experimental datasets, hardware calibration snapshots, raw physical quantum processor (QPU) measurement bitstring histograms, statistical control audits, SHA-256 checksums, and deterministic verification scripts supporting the *Scientific Reports* manuscript on **CalFrame**.

To maintain unambiguous claim boundaries across all archived artifacts:

- **Physical QPU Execution (10-Qubit Pinned IBM Heron r2 Patch):** All physical hardware measurements execute frozen native-ISA circuits (`{cz, rz, sx, x, measure}`, `optimization_level=0`, zero re-transpilation, zero explicit `Delay` instructions, zero dynamical decoupling/twirling/readout mitigation, `2,048` shots/circuit) on the pinned 10-qubit patch `[21, 36, 41, 42, 43, 56, 60, 61, 62, 63]` of 156-qubit IBM Heron r2 processors (`ibm_fez`, `ibm_marrakesh`, and held-out `ibm_kingston`), spanning:
  1. **Original 3-QPU Z-basis campaign:** `180` circuits (`368,640` shots) across `ibm_fez`, `ibm_marrakesh`, and held-out `ibm_kingston`.
  2. **Original phase-sensitive `{X,Y,Z}` campaign:** `36` circuits (`73,728` shots) on `ibm_fez`.
  3. **Counterbalanced & randomized interleaved repeat campaign (V6):** `156` circuits (`319,488` shots; `92 s` QPU time) across `ibm_fez` (Latin-square Z-basis `0..59`, exact within-block mean `3.0000` and global mean `29.5000` per arm), held-out `ibm_kingston` (exact reversed counterbalance `pos_kingston = 59 - pos_fez`, cross-chip $r = -1.0000$), and `ibm_fez` randomized `{X,Y,Z}` (`0..35`, zero adjacent same-workload/arm/basis transitions). Two-way fidelity residual vs. batch-index correlation is negligible (`ibm_fez` $r = -0.0033$, `ibm_kingston` $r = +0.0033$, pooled `n=120` $r = +0.0002$, $p = 0.9986$), confirming order-invariance ($r = 0.9907$ on `ibm_fez`, $r = 0.9925$ on `ibm_kingston` vs. original runs).
- **29-Term LiH Pauli Observable:** Evaluates the 29 single-axis Pauli strings (`21 Z, 4 X, 4 Y`) of `LiH.json` under synthetic dimensionless weights $c_j = (-1)^j / \mathrm{wt}(P_j)$ ($\sum|c_j|=16.5$, $O_{\text{exact}} = 0.090825$), **not** an *ab initio* Hartree ground-state energy. Both 29-term Pauli MAE and exact covariance-aware 2,048-shot $\hat{O} \pm \mathrm{SE}$ are independently recomputed directly from raw bitstrings for both the original and randomized-order IBM Fez runs.
- **Classical Compilation Scalability:** Up to `156` qubits (`200` Pauli terms, zero hazard windows) on the full `ibm_fez` coupling map and up to `5,000` Pauli terms on `27–50`-qubit graphs (`data/benchmarks/SCALABILITY_156Q.json`) — strictly classical compilation and symplectic verification, not physical 156-qubit execution.
- **Offline Modeled Hardware Heterogeneity:** Degraded IBM Heron r2 (`ibm_fez`, `ibm_marrakesh`, `ibm_kingston`) and asymmetric unidirectional IBM Eagle r3 (`FakeSherbrooke`, `FakeBrisbane`, held-out `FakeOsaka`) ASAP schedule evaluations (`data/benchmarks/DEGRADED_HERON_RESULTS.json`) — strictly offline modeled compilation schedules (`0` QPU jobs).

---

## 2. One-Command Verification & Table Reproduction

All verification scripts require **Python 3.10+ standard library only** (zero external packages such as NumPy, SciPy, or Qiskit).

```bash
# 1. Run complete archive integrity, SHA-256, zero-NaN, privacy/IP hygiene, and table parity verification
python -B scripts/verify_artifact_integrity.py

# 2. Verify all 8 manuscript & V6 interleaved tables deterministically from raw data/ JSONs
python -B scripts/reproduce_tables.py --check-only

# 3. Print full verified tables in GitHub-flavored Markdown or structured JSON
python -B scripts/reproduce_tables.py --markdown
python -B scripts/reproduce_tables.py --json

# 4. Verify specific subsets (e.g., V6 interleaved repeat tables only)
python -B scripts/reproduce_tables.py --tables v6_z v6_contrasts v6_phase --markdown
```

---

## 3. Repository Directory Map

```text
calframe-results-artifact/
├── README.md                                            # Archive overview, verification commands, table-to-JSON map
├── LICENSE                                              # Dual license (CC-BY-4.0 for data; MIT for verification scripts)
├── CITATION.cff                                         # Machine-readable citation metadata
├── SHA256SUMS.txt                                       # Exact SHA-256 manifest covering all 26 files in data/ and scripts/
├── data/
│   ├── calibration_snapshots/
│   │   ├── LIVE_3QPU_SNAPSHOTS.json                     # Sanitized Heron r2 calibration snapshot (Nov 28, 3 QPUs)
│   │   ├── IBM_TELEMETRY_SNAPSHOTS_NOV27.json           # Sanitized Heron r2 calibration snapshot (Nov 27, 3 QPUs)
│   │   └── LIVE_TELEMETRY_V6.json                       # Sanitized V6 Heron r2 calibration snapshot (Dec 4, ibm_fez & ibm_kingston)
│   ├── qpu_raw_counts/
│   │   ├── RAW_COUNTS_3QPU.json                         # Frozen 2,048-shot raw bitstring counts (180 circuits, 3 QPUs)
│   │   ├── SUMMARY_3QPU.json                            # Per-QPU and pooled 3-QPU Hellinger fidelity & TVD summaries
│   │   ├── PREFLIGHT_MANIFEST.json                      # Exact noiseless ideal distributions & 12-workload specification
│   │   ├── PHASE_QPU_RESULTS.json                       # Original {X,Y,Z} phase-sensitive physical IBM Fez counts & metrics
│   │   ├── PHASE_QPU_PREFLIGHT.json                     # Ideal {X,Y,Z} distributions, Aer noisy baselines, 29-term LiH spec
│   │   ├── RAW_COUNTS_V6_INTERLEAVED.json               # V6 counterbalanced/randomized raw bitstring counts (156 circuits, 319,488 shots)
│   │   └── INTERLEAVED_QPU_RESULTS_V6.json              # V6 per-chip/pooled fidelity, drift diagnostics, Holm contrasts & 29-term LiH audit
│   └── benchmarks/
│       ├── HYBRID_PAULI_CALENDAR_ANALYSIS.json          # CalFrame-R (3-snapshot minimax) and Suite-1 transfer evaluation
│       ├── FACTORIAL_2X2X2.json                         # Full 2x2x2 (F, C, U) component factorial & Yates decomposition
│       ├── ADDED_SOTA_BASELINES.json                    # Real-Hamiltonian (15 workloads) & 18-circuit external SOTA baselines
│       ├── REAL_CHEMISTRY_15_SUMMARY.json               # 15 real chemistry/combinatorial Hamiltonian dual-contract summary
│       ├── SCALABILITY_156Q.json                        # Classical scaling up to 156q (200 terms) & 5,000 terms (27–50q)
│       ├── DEGRADED_HERON_RESULTS.json                  # Modeled Heron r2 degraded & Eagle r3 asymmetric calibration profiles
│       ├── FAIR_SOTA_RESULTS.json                       # Contract-separated ([S] vs. [O]) 18-circuit external SOTA results
│       ├── CLUSTERED_STATS_3QPU.json                    # Workload-clustered bootstrap CIs, ICC_W, and crossed random effects
│       ├── FINITE_SHOT_CONTROLS.json                    # 2,048-shot finite-sampling ceiling & bias-adjusted Hellinger ratios
│       ├── SELECTIVE_FLUSH_CROSSOVER.json               # Suite-2 selective-flush ablations & controlled diagonal crossover
│       ├── HOLM_AND_STATS_AUDIT.json                    # Exact k/4096 Wilcoxon, Holm-2/Holm-7, and n=3 multi-basis audit
│       ├── LIH_29TERM_AUDIT.json                        # 29-term synthetic-weight LiH covariance-aware shot SE & z-audit
│       ├── SHARED_PLACEMENT_CONTROL.json                # 12-workload Heron-10q shared-placement attribution decomposition
│       └── TQE_CONTROLS_SUMMARY.json                    # Consolidated statistical, crossover, LiH, and placement control summary
└── scripts/
    ├── reproduce_tables.py                              # Pure-stdlib deterministic table & statistics verifier (8 tables, 53 rows)
    └── verify_artifact_integrity.py                     # Pure-stdlib SHA-256, zero-NaN, privacy/IP, and table auditor
```

*(Note: Eagle r3 calibration patch profiles for `FakeSherbrooke`, `FakeBrisbane`, and held-out `FakeOsaka` are archived inside `data/benchmarks/DEGRADED_HERON_RESULTS.json` under `eagle_asymmetric_unidirectional.patches`.)*

---

## 4. Exact Table-to-JSON Provenance Map

| Verification Scope (`--tables`) | Source JSON Artifact(s) | Independently Verified Quantities |
| :--- | :--- | :--- |
| **2×2×2 Component Factorial & Selective-Flush Ablation** (`3`) | `data/benchmarks/FACTORIAL_2X2X2.json`, `data/benchmarks/HYBRID_PAULI_CALENDAR_ANALYSIS.json` | All 11 compiler rows (nominal makespan, native CX, terminal CX, 1Q gates, 2Q depth, error proxy, unseen transfer) + exact secondary Yates effects ($I_{FC}$, $\Delta_U$, $I_{CU}$, $I_{FU}$) |
| **Topology-Stratified 2×2×2 Decomposition** (`4`) | `data/benchmarks/FACTORIAL_2X2X2.json` | Line (`6q, 8q`), 2D Grid (`6q, 8q`), Honeycomb (`6q, 8q`), Heavy-Hex (`7q, 10q`), and 8-circuit aggregate main and interaction effects |
| **Original 3-QPU Physical 10q Hellinger Fidelity** (`9`) | `data/qpu_raw_counts/RAW_COUNTS_3QPU.json`, `SUMMARY_3QPU.json`, `PREFLIGHT_MANIFEST.json`, `data/benchmarks/FINITE_SHOT_CONTROLS.json` | Recomputes per-QPU (`ibm_fez`, `ibm_marrakesh`, held-out `ibm_kingston`) and pooled output-distribution $F_H$ and TVD directly from raw 2,048-shot bitstrings + finite-shot bias-adjusted $F_H$ |
| **Original 3-QPU Workload-Clustered Contrasts** (`10`) | `data/benchmarks/CLUSTERED_STATS_3QPU.json`, `data/benchmarks/HOLM_AND_STATS_AUDIT.json` | Recomputes exact two-sided Wilcoxon $k/4096$ $p$-values, Holm-2 primary (`0.002930`, `0.026855`), Holm-7 all contrasts, clustered 95% CIs, RoM, MoR, and $\mathrm{ICC}_W$ |
| **Original `{X,Y,Z}` & 29-Term Synthetic-Weight LiH** (`11`) | `data/qpu_raw_counts/PHASE_QPU_RESULTS.json`, `PHASE_QPU_PREFLIGHT.json`, `data/benchmarks/LIH_29TERM_AUDIT.json` | Recomputes physical $F_H$ across 36 circuits, 29-term Pauli MAE, $|\Delta O|$, and exact covariance-aware 2,048-shot $\hat{O} \pm \mathrm{SE}$ directly from raw bitstrings |
| **V6 Counterbalanced Interleaved 2-Chip Repeat** (`v6_z`) | `data/qpu_raw_counts/RAW_COUNTS_V6_INTERLEAVED.json`, `INTERLEAVED_QPU_RESULTS_V6.json`, `PREFLIGHT_MANIFEST.json` | Recomputes `ibm_fez` & held-out `ibm_kingston` $F_H$ and TVD directly from raw bitstrings, verifies exact schedule counterbalance (`within_block_mean = 3.0`, `global_mean = 29.5`, `pos_fez + pos_kin = 59`), and independently recomputes two-way batch-index drift residuals ($r = -0.0033$, $+0.0033$, pooled $+0.0002$) |
| **V6 Interleaved Workload-Clustered Contrasts** (`v6_contrasts`) | `data/qpu_raw_counts/RAW_COUNTS_V6_INTERLEAVED.json`, `INTERLEAVED_QPU_RESULTS_V6.json`, `PREFLIGHT_MANIFEST.json` | Recomputes exact $n=12$ two-sided Wilcoxon $k/4096$ $p$-values, Holm-2 (`0.004883`, `0.052246`), Holm-7 (`0.009766`, `0.104492`, `0.003418`, ...), per-chip $\Delta F_H$, and pooled RoM directly from raw bitstrings |
| **V6 Randomized `{X,Y,Z}` & 29-Term LiH Repeat** (`v6_phase`) | `data/qpu_raw_counts/RAW_COUNTS_V6_INTERLEAVED.json`, `INTERLEAVED_QPU_RESULTS_V6.json`, `PHASE_QPU_PREFLIGHT.json` | Verifies zero adjacent same-workload/arm/basis repeats (`0..35`), recomputes all 36 circuit $F_H$ values, and recomputes 29-term synthetic-weight LiH Pauli MAE (`0.0511` CF-V, `0.0520` CF-R) and exact covariance-aware $\hat{O} \pm \mathrm{SE}$ directly from raw bitstrings |
| **Selective-Flush Crossover, Shared-Placement, SOTA & Scaling** | `SELECTIVE_FLUSH_CROSSOVER.json`, `SHARED_PLACEMENT_CONTROL.json`, `ADDED_SOTA_BASELINES.json`, `REAL_CHEMISTRY_15_SUMMARY.json`, `FAIR_SOTA_RESULTS.json`, `SCALABILITY_156Q.json`, `DEGRADED_HERON_RESULTS.json` | Suite-2 `MaxCut`/`LABS`/`LiH`/`UCCSD` crossover, additive placement vs. synthesis attribution, 15 real Hamiltonians, contract-separated SOTA, 156q classical scaling, and modeled Heron r2 / Eagle r3 heterogeneity |

---

## 5. Sanitization & Privacy Statement

All archived JSON files have been audited and sanitized for public scientific release:
- Raw IBM Quantum Runtime job identifiers are replaced with one-way SHA-256 digests (`job_id_sha256`).
- Zero IBM Cloud CRNs, API keys, authentication tokens, account identifiers, or local machine filesystem paths are present anywhere in this archive.
- Zero `NaN` or infinite floating-point values exist in any dataset.

---

## 6. Code Availability & Licensing

- **Data Availability:** All experimental result JSONs, sanitized calibration snapshots, raw QPU count histograms, and SHA-256 manifests are publicly archived in this repository under the **Creative Commons Attribution 4.0 International (`CC-BY-4.0`)** license.
- **Code Availability:** Standalone pure-stdlib verification and table-reproduction scripts (`scripts/reproduce_tables.py`, `scripts/verify_artifact_integrity.py`) are publicly archived in this repository under the **MIT License**. To protect intellectual property prior to full software release, the core CalFrame compiler implementation source code is not included in this public results archive and is available from the corresponding author (**J. Vijayashree**, SCOPE, VIT Vellore) upon reasonable editorial or peer-review request.
