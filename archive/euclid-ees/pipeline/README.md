# Euclid EES 阶段 0 流水线

依次运行即可，每一步只读上一步写进 `../data/` 或 `work/` 的文件。下载和中间产物放在 `work/`，该目录不进 git。
需要的 Python 包：numpy、scipy、astropy、sep、matplotlib。网络访问：ESA TAP、IRSA 的 S3 存储桶、JPL Horizons、SkyBoT、Gaia TAP。

| 步骤 | 脚本 | 做什么 | 产出 |
|---|---|---|---|
| S1 | `01_inventory.py` | 用 ESA TAP 列出 EES 全部曝光，S3 上的文件，序列之间的重叠 | `data/inventory.json`、`work/coverage.npz` |
| S2 | `02_predict.py` | SkyBoT 圆锥检索 + Horizons（观测者 Euclid，`500@-680`）预报已知 TNO；按 PHASE0_PLAN §2 选子区 | `data/known.json`、`data/subset.json` |
| S3 | `03_download.py` | 分段并行下载 STK/WGT/PSF（每个序列约 6.6 GB，约 45 秒） | `work/stk/` |
| S4 | `04_extract.py`、`04b_driver.py` | sep 分块提取源；孔径改正；保存已知天体的小图；用完删掉大图 | `work/cat/OBS.npz`、`data/extract_OBS.json` |
| S5 | `05_timing.py` | 用单次曝光（DET）里的主带小行星拖尾校准曝光中点：+9.3 秒 | `data/timing.json` |
| S6 | `06_astrometry.py` | 对 Gaia DR3（按自行推到历元）做天体测量检验和可选的三次多项式改正 | `data/astrometry.json`，并在源表中写入 `ra_c/dec_c` |
| S7 | `07_recover.py` | 在预报误差范围内找回已知 TNO，逐个记录丢失原因 | `data/recover.json` |
| S8 | `10_inject.py` | 在一张叠加图里注入 3200 个经验 PSF 点源，测完整度与位置误差 | `data/inject_66306.json` |
| S9 | `08_motion.py` | 运动天体搜索：非静止源三历元连线（第 1 层）+ 慢速拟合（第 2 层）。轨迹模型含观测者加速度项（DECISIONS D5）。`--null S` 为零假设测试，`--fake N` 为假天体测试 | `data/motion.json`、`motion_null_*.json`、`motion_fake.json` |
| S9 | `09_vet.py` | 每条轨迹的三历元截图，以及首历元位置的对照图 | `work/look/cand_N.png`、`data/vet.json` |
| S10 | `11_nisp.py` | 在 NISP 单次曝光 Y/J/H 上做强制孔径测光 | `data/nisp.json` |
| S11 | `12_report.py` | 汇总全部数字并作图 | `data/phase0.json`、`figures/` |

公共函数在 `common.py` 里，包括带重试的 HTTP、TAP、S3 列表、FITS 头分段读取、叠加图局部截取和历元计算。

**几个容易出错的地方**（详见 PHASE0_REPORT.md 第 5 节）：

- 观测者必须是 Euclid（`500@-680`）。
- 曝光中点是开始时间 + EXPTIME/2 + 9.3 秒。
- 叠加图的历元按曝光时长加权。
- `known.json` 里的 `rate_arcsec_h` 是 12 月 27 日的瞬时值，那时很多 TNO 接近留点，速度不代表整个 EES 期间。

## 外部核实（PLAN_EXT.md）

| 步骤 | 脚本 | 做什么 | 产出 |
|---|---|---|---|
| A1–A2 | `ext_a_mpc.py sbdb` | SBDB（a>25 或 q>15）→ 二体预筛 → Horizons（`500@-680`）在每条轨迹首历元的位置、速度、3σ 椭圆 → 按判据比对 | `work/a1_horizons.json`、`work/a2_match.json` |
| A3 | `ext_a_mpc.py itf` | MPC ITF 中 2023-12-20 至 2024-01-10、RA 10–15°、Dec 3–8° 的观测，按视差线 ±10′ 和速度比对 | `work/a3_itf.json` |
| A4 | `ext_a_mpc.py merge` | 汇总 | `data/mpc_match.json` |
| B1 | `ext_b_fetch.py ccds/fetch` | NOIRLab 档案按 HDU 取 P5 的 instcal（只取含目标视差线的 18 块 CCD） | `work/decam/*.fits` |
| B2 | `ext_decam.py calib` | 每块 CCD 对 Gaia DR3 重新做天体测量（0–3 阶多项式，交叉验证选阶）；用 Gaia XP 合成星等定零点 | `work/decam/calib.json` |
| B3–B4、C | `ext_bc_search.py known / cand` | 移位叠加（r、r+i、r+i+z），匹配滤波 S/N，三维直线运动模型的视差线，线上搜索，静止源剔除（LS DR10、12-30 DECam），假视差线 | `work/bc/*.json`、`*.npz` |
| D2 | `ext_d2_nisp_blank.py` | NISP 空白对照（照 `11_nisp.py` 测光） | `data/ext_d2_nisp.json` |
| D3 | `ext_d3_ghost.py` | #12、#15 的鬼像检查 | `data/ext_d3_ghost.json` |
| 汇总 | `ext_report.py` | 判定、图 | `data/ext.json`、`figures/ext_fig*.png`、`img/ext_fig*.png` |

`ext_common.py` 是共用的几何：观测者位置（Horizons 矢量：Euclid、地心、W84 台站）和"给定距离 Δ 的三维直线运动"模型。
