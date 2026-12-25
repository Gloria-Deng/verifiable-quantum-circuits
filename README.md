<p align="right">
  <a href="README_zh.md">
    <img src="https://img.shields.io/badge/Language-%E4%B8%AD%E6%96%87-blue?style=for-the-badge" alt="Switch to Chinese">
  </a>
</p>

# Verifiable Quantum Circuit Compilation & Hardware Cost Optimization (VQCC)

An independent engineering project for the **Google Verifiable Quantum Circuit Compilation** challenge, targeting qubit-width compression, Boolean-algebraic reuse certification, three-qubit-gate cancellation peephole optimization, and joint fixed-point precision compression across three large-scale verifiable quantum circuits (`invsqrt` integer inverse square root, `DQI` decoded quantum interferometry combinatorial optimization, and `DFTHCSOS` quantum chemistry simulation).

---

## Key Results (Continuously Updated)

- **Latest Public LB Score (2026-12-07)**: All three tasks pass official full-scale equivalence verification, raising the geometric-mean Public LB score to **33.62518** (Submission `59481986`, steadily advancing from `33.29022` → `33.62309` → `33.62516` → **`33.62518`**).

---

## Compilation & Algebraic Optimization Pipeline

1. **Boolean-Polynomial `CCX -> CX` Local Algebraic Rewrite Certifier (`src/dqi_certify_reuse.py`)**:
   - Implements a Square-Free Boolean Polynomial Algebra with lazy symbolic handling of high-degree products to efficiently prove equivalence of degenerate `CCX`/`CCZ` pair simplifications and rewrite circuits in place on binary streams.
2. **Multi-Channel Live-Word Width Analysis & Bit-Vector Scanning (`src/dqi_live_words.cpp`, `src/dqi_width.cpp`, `src/dqi_implication_scan.cpp`)**:
   - Tracks cross-operation live windows of qubits and ancilla words from initialization to release in C++, combining interval-graph coloring reuse with 64-bit bit-vector sampling to scan for zero-counterexample redundant controls.
3. **Sliding-Window Three-Qubit Cancellation & HMR/CZ Affine Pairing (`src/kmb_cancel.py`, `src/kmb_3pair.py`, `src/ccx_dups.py`, `src/ccx_hmrcz_pairs.py`, `src/tof_pair_search.py`, `src/peephole_v17.py`)**:
   - Commutes across purely diagonal gate boundaries (`CZ / Z / S / T / HMR`) to capture adjacent cancelling symmetric three-qubit gates (`CCX`/`CCZ`/`CSWAP`) and automatically search for shallower equivalent Toffoli decompositions.
4. **Exhaustive 3,133,452-Point Fixed-Point Error & Period Verification for `invsqrt` (`src/constseed_calibrate.py`, `src/inv_period.py`, `src/estimate_score.py`)**:
   - Uses exact integer arithmetic over the full domain `MAX_X = 3,133,452` to certify two-step Newton-Raphson bitwidths and 26-bit mantissa truncation error margins.

---

## Repository Structure

```text
verifiable-quantum-circuits/
├── src/
│   ├── dqi_certify_reuse.py       # Square-free Boolean polynomial algebraic reuse certifier & rewriter
│   ├── dqi_live_words.cpp         # Ancilla qubit live-range word-level tracker and overwrite scanner
│   ├── dqi_width.cpp / dqi_implication_scan.cpp
│   ├── kmb_cancel.py / kmb_3pair.py / peephole_v17.py  # Cross-diagonal sliding-window gate cancellation suite
│   ├── ccx_dups.py / ccx_hmrcz_pairs.py / ccx_pairs_affine.py / tof_pair_search.py
│   ├── constseed_calibrate.py / inv_period.py / estimate_score.py
├── requirements.txt
└── LICENSE
```

---

## Quick Start

```bash
pip install -r requirements.txt
python src/constseed_calibrate.py
python src/estimate_score.py 60774 244394635837 244258684
g++ -O3 -std=c++17 src/dqi_width.cpp -o dqi_width
g++ -O3 -std=c++17 src/dqi_live_words.cpp -o dqi_live_words
```
