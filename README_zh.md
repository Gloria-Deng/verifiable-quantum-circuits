<p align="right">
  <a href="README.md">
    <img src="https://img.shields.io/badge/Language-English-blue?style=for-the-badge" alt="Switch to English">
  </a>
</p>

# 可验证量子线路编译与硬件代价优化（VQCC）

**Google Verifiable Quantum Circuit Compilation（可验证量子线路编译挑战赛）** 独立工程，围绕三大高规模可验证量子线路（`invsqrt` 整数倒平方根、`DQI` 解码组合优化、`DFTHCSOS` 量子化学模拟）开展量子比特宽度压缩、布尔代数重用证明、三门对可消元窥孔优化与定点精度联合压缩。

---

## 核心成果（持续刷新）

- **最新公开榜成绩（2026-12-07）**：三任务官方全规模等价性验证全部通过，公开榜几何平均总分提升至 **33.62518**（提交编号 `59481986`，由 `33.29022` → `33.62309` → `33.62516` → **`33.62518`** 持续推进）。

---

## 原创编译与代数优化链路

1. **布尔多项式 `CCX -> CX` 局部代数重写验证器（`src/dqi_certify_reuse.py`）**：
   - 实现无平方布尔多项式环（Square-Free Boolean Polynomial Algebra）与大乘积惰性符号化模块，高效证明局部受控非门（CCX/CCZ）对间的等价简并替换并在二进制流上原地重写电路。
2. **多通道并行生存字宽度分析与位向量扫描（`src/dqi_live_words.cpp`、`src/dqi_width.cpp`、`src/dqi_implication_scan.cpp`）**：
   - 在 C++ 中精确追踪量子比特及伴随子字组从初始化到释放的跨操作活跃窗口，结合区间图着色复用与 64 位位向量采样扫描零反例冗余控制位。
3. **三门组滑窗抵消与 HMR/CZ 仿射配对消元（`src/kmb_cancel.py`、`src/kmb_3pair.py`、`src/ccx_dups.py`、`src/ccx_hmrcz_pairs.py`、`src/tof_pair_search.py`、`src/peephole_v17.py`）**：
   - 跨越纯对角门（`CZ / Z / S / T / HMR`）边界精准捕捉可交换连续对称三量子比特门（CCX/CCZ/CSWAP），自动搜索更浅 Toffoli 门数等价分解方案。
4. **`invsqrt` 全定义域 3,133,452 点定点误差与周期核查（`src/constseed_calibrate.py`、`src/inv_period.py`、`src/estimate_score.py`）**：
   - 在全部 `MAX_X = 3,133,452` 输入上用严格整数算术校验两步 Newton-Raphson 位宽与 26 位尾数截断上限误差余量。

---

## 仓库结构

```text
verifiable-quantum-circuits/
├── src/
│   ├── dqi_certify_reuse.py       # 无平方布尔多项式代数重用验证与重写器
│   ├── dqi_live_words.cpp         # 辅助量子比特活跃期字级追踪与复写扫描
│   ├── dqi_width.cpp / dqi_implication_scan.cpp
│   ├── kmb_cancel.py / kmb_3pair.py / peephole_v17.py  # 跨对角门窗口门抵消套件
│   ├── ccx_dups.py / ccx_hmrcz_pairs.py / ccx_pairs_affine.py / tof_pair_search.py
│   ├── constseed_calibrate.py / inv_period.py / estimate_score.py
├── requirements.txt
└── LICENSE
```

---

## 快速开始

```bash
pip install -r requirements.txt
python src/constseed_calibrate.py
python src/estimate_score.py 60774 244394635837 244258684
g++ -O3 -std=c++17 src/dqi_width.cpp -o dqi_width
g++ -O3 -std=c++17 src/dqi_live_words.cpp -o dqi_live_words
```
