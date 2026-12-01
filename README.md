# 可验证量子线路编译与硬件代价优化（VQCC）

**Google Verifiable Quantum Circuit Compilation（可验证量子线路编译挑战赛）** 独立工程，围绕三大高规模可验证量子线路（`invsqrt` 整数倒平方根、`DQI` 解码组合优化、`DFTHCSOS` 量子化学模拟）开展量子比特宽度压缩、窥孔门抵消与定点精度硬件代价联合优化。

---

## 核心成果

- **最终竞赛得分**：公开榜几何平均总分 **33.29022**（提交编号 `59047304`），三条基准线路均通过官方全规模等价性验证器。

### 原创优化链路

1. **`invsqrt` 定点多项式精度与位宽裁剪（`src/constseed_calibrate.py`）**：
   - 在全部 **3,133,452** 个离散输入点（`N_P = 10`, `MAX_X = 3,133,452`）上用精确整数算术标定 Newton-Raphson 两步迭代位宽（`n1_frac`, `n2_guard`, `out_frac`）与分段三次初值多项式（`pwq3`）。
   - 验证在固定小数相位 `F = 37` 与 26 位有效数字截断策略下的最坏误差容限余量，显著缩减量子乘法器电路宽度与 Toffoli 代价。
2. **量子比特生命周期图着色与宽度压缩（`src/dqi_width.cpp`）**：
   - 解析可逆逻辑线路中临时辅助（scratch）量子比特的 may-nonzero 精确活跃区间；
   - 对非重叠区间进行精确区间图着色复用，在不破坏不可逆清零约束的前提下大幅降低 DQI 线路总量子比特数。
3. **跨窗口 `CCX / CCZ` 窥孔门消除与蕴含控制扫描（`src/peephole_v17.py`、`src/dqi_implication_scan.cpp`）**：
   - 使用 64 位位向量并行多采样追踪（`xorshift64` + 伴随子掩码）扫描 `CCX / CCZ` 控制端恒真/恒假触发频次，定位可安全降阶或折叠的控制条件；
   - 多轮扫描相隔仅为对角门（`CZ / Z / S / T`）的可交换窗口并消除成对逆向 `CCX / CCZ / SWAP` 门。
4. **三路线几何平均代价估计器（`src/estimate_score.py`）**：
   - 依据三条基准线路参考代价实时换算提交硬件性价比增益，避免低效占用每日提交配额。

---

## 仓库结构

```text
verifiable-quantum-circuits/
├── src/
│   ├── peephole_v17.py           # CCX / CCZ 跨对角门窗口窥孔消元工具
│   ├── constseed_calibrate.py    # 3,133,452 点 invsqrt 全定义域定点精度标定
│   ├── dqi_width.cpp             # DQI 辅助量子比特活跃期分析与区间着色复用
│   ├── dqi_implication_scan.cpp  # 基于 bit-packed 采样的控制比特冗余扫描器
│   └── estimate_score.py         # 三线路几何平均分离线核算工具
├── requirements.txt
└── LICENSE
```

---

## 快速开始

```bash
pip install -r requirements.txt

# 1. 运行全定义域定点精度扫描
python src/constseed_calibrate.py

# 2. 离线计算三线路几何平均分
python src/estimate_score.py 62000 730000000000 100000000

# 3. 编译并运行 C++ DQI 宽度复用与冗余控制扫描
g++ -O3 -std=c++17 src/dqi_width.cpp -o dqi_width
g++ -O3 -std=c++17 src/dqi_implication_scan.cpp -o dqi_scan
```
