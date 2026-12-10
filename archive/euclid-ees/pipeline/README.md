# Euclid EES 流水线（阶段 0 与阶段 1）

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

## 阶段 1（全部 149 个观测，计划见 `PHASE1_PLAN.md`，改动见 `DECISIONS.md` D7–D15）

| 步骤 | 脚本 | 做什么 | 产出 |
|---|---|---|---|
| P1 | `14_survey.py` | 逐个观测下载、提取、Gaia 定标，用完删掉大图；可断点续跑 | `work/cat/OBS.npz`、`data/extract_OBS.json`、`data/survey_status.json` |
| P1 | `17_inject_set.py` | 事先选定的 8 个观测上做注入测试（缺大图时重新下载） | `data/inject_OBS.json` |
| P2 | `15_tiles.py` | 沿赤经分 0.3° 的块搜索；每块同时做零假设（时间平移 150/300/450/600）和 70 个假天体 | `data/tiles/tile_NN.json` |
| P3 | `18_collect.py` | 合并各块；块内行号换算成整表行号（D11）；认证复查（D10）；冻结 | `data/phase1_tracks.json` |
| P5 | `19_reveal.py` | 冻结后才运行：截图、自动剔除规则 1–3（D11、D12）、合并人工审核；`--rule3-scan` 记录权重图零值区 | `work/look/p1_*.png`、`data/phase1_vet.json`、`data/phase1_wgt_holes.json` |
| P5 | `19b_sheets.py` | 人工审核用的拼图（同一比例尺） | `work/look/sheet_NN.png` |
| P6 | `07_recover.py --all` | 全部观测上的已知天体找回 | `data/recover_all.json` |
| P6 | `16_single.py --phase1` | 单次曝光（DET）天体测量与带加速度的距离拟合，先在已知 TNO 上验证（D8） | `data/single_phase1.json` |
| P6 | `11_nisp.py --phase1` | NISP Y/J/H 强制测光 | `data/nisp_phase1.json` |
| P7 | `20_mpc.py` | 与 MPC ITF 未归属观测比对 | `data/mpc_itf.json` |
| P7 | `21_density.py` | 效率改正的面密度 N(<m)，按黄纬分组，另给去掉阶段 0 开发集的版本；规则 2 和 wrel 两个完整度因子（D13） | `data/density.json` |
| P8 | `22_report.py` | 汇总全部数字并作图 | `data/phase1.json`、`figures/p1_*` |
| P8 | `23_page1.py` | 网页阶段 1 部分的数据和展示截图（截图只取一次，缓存在 `work/`） | `data/page1.json`、`img/p1/` |
| D15 | `25_decam_pilot.py predict/ccds/fetch/stack/analyse/plot` | DECam P5 小试验：2 个已知 TNO + 2 条候选的视差线搜索 | `data/decam_pilot.json`、`figures/p1_decam_pilot*.png` |

## 阶段 2（计划见 `PHASE2_PLAN.md`，改动见 `DECISIONS.md` D16–D17，报告 `PHASE2_REPORT.md`）

| 步骤 | 脚本 | 做什么 | 输出 |
|---|---|---|---|
| A | `26_decam.py headers/targets/fetch [N1\|N0]/run/summary/twonight/plot` | DECam 全量核对：419 个目标的视差线搜索、200 个空白窗口、方法关卡、两晚核对（`DECAM_RULE=D16` 为事后敏感性分析，不用于结论） | `data/decam_targets.json`、`data/decam_phase2.json`、`figures/p2_decam_*.png` |
| B | `27_nisp.py blanks/inject/summary/plot` | NISP 重测：对称剔除离群帧、两波段 S/N ≥ 4，1186 条空白、200 条注入、分档纯度 | `data/nisp_phase2.json`、`figures/p2_nisp.png` |
| C | `28_phase2.py` | 分级 A/B/C | `data/phase2.json` |
| D14 | `24_nisp_blank_pilot.py`、`24b_nisp_robust.py` | NISP 空白对照试跑（80 条候选 × 2 条平移）；对称剔除离群帧、两波段判据的探索性比较 | `data/nisp_blank_pilot.json` |

**阶段 1 新增的注意事项：**

- 块搜索里检出的行号 `i` 是该块赤经窗口子表的行号；要查整张星表，先用 `18_collect.global_rows` 换算（D11）。
- 静止残留检验按拟合轨迹预言的位移判断"是否已移开"，不按检出点本身（D11）。
- 叠加图权重图在单次覆盖区有很多宇宙线小洞；"边缘或缺口"只认截断或延伸到截图边上的大片零权重区（D12）。
- 面密度用的面积必须与假天体的放置条件一致：≥3 个满深度叠加图覆盖（16.01 平方度），不是清单网格的 17.25 平方度；计数也只算首个检出落在这块面积里的轨迹（D13）。
- 假天体的 wrel 设成了 1，没有经过 wrel > 0.5 这道筛选；用最近真实源（10″ 内）的 wrel 补算，效率乘 0.963（D13）。

## 外部核实（PLAN_EXT.md，决定见 `DECISIONS_EXT.md`）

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
