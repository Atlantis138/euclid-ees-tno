# 数据说明与阅读路径

版本 1.0，2026-12-24 UTC。供彭文翰的研究环境私下使用。归档来源为项目仓库、公开 Euclid DR1 科学产品与两批合作观测记录。本包未附通信原文、地址或凭据。表格仍包含合作阶段的目标位置与代号，不能当成对外发布的目录。

## 从何处读起

1. 在根目录阅读 CLAUDE_TASK.md。研究目的、样本边界、个例、控制实验和交付要求均在文内。
2. 先执行 python tools/audit.py 与 python tools/replay.py。前者不需要额外库。环境可用时先记录版本，测试环境为 Python 3.12、NumPy 2.3.5、Astropy 7.2.0、SciPy 1.17.0。通过后应见 532/7380/2851，旧试验合格帧 21+13。运行时不要用 python -O。
3. 使用 checks/ 内的结果核对本地生成物。运行产物放入另一个目录，避免改动本包。除 tools/fetch.py 显式传入 --fetch 外，程序不需要下载科学数据。新程序不包含最终的光变分析，须根据任务书实现并验证。

## 数据字典

| 文件 | 范围及用途 |
|---|---|
| data/targets.csv | 每目标一行。target 是 P1-xxx，trkSub 为提交者代号，大小写有意义。batch 为 A 或 B，role 为本次拟定的 PRIMARY、PILOT、EXTENSION、CASE。phase1_status 是最初保留或剔除，tier、角速度（角秒/小时）、位置角（度）和检测访问取自原搜索。起止与跨度按合作位置时刻，非完整可见窗口。 |
| data/positions.csv | 合作 ADES 精简表，保留 obsSubID 和每条的位置、UTC 中点、误差与相关系数、有效曝光秒数。键 id 为本包的行标记，区别于官方编号。坐标为度，位置误差为角秒，解释切平面 RA 误差时核对 ADES 约定。quad1 为从 1 起的象限号，x0、y0 是标识符中像素序号减一。叠加行只保存一组参考像素，不能将它套给其他成员曝光。dithers 必须读为字符串。请勿将此精简表提交给 MPC。 |
| data/compare_only.csv | 相同 id 关联原表的 mag、rmsMag、band，待主要算法冻结后再用。空白保持缺失。同一目标的 B 批同一访问只计一次。近似 G 和本研究 VIS 之间有系统差。A 批有 4,955 行非空星等、2,139 组有星等的访问。B 批 504 组访问中有 495 组有星等。 |
| data/plan.csv | 逐目标逐长曝光的几何清单。mid_mjd_utc 为 UTC 修正中点，approx_ra_deg、approx_dec_deg 为局部预测。guess_quad_1based 与 alt_quad_1based 为第一、备用象限。guess_x0/y0 和距边界像素为仿射初估，取数时必须用真实头。reported_visit 与 phase1_detected_visit 是合作文件、早期搜索是否记有该次访问。origin 为 single、stack_member、unlisted，pos_id 关联位置行。extrap_hours 为超出原始位置区间的时长，max_resid_as 是初始轨迹的最大残差，绝非外推误差。vis_file 为远端文件名。 |
| data/inv.json、geom.json | 只为定位服务的 593 张 VIS 长曝光索引与几何元数据。inv 按访问索引，seq 从 0 起，dither=seq+1。geom 中每条依次为访问、dither、中心赤经与赤纬、位置角、起始 MJD 和边界数据。恢复 WCS 以远端头为准。 |
| data/source_fingerprints.csv | 第一批文件及第二批 v2 原附件的 SHA-256，便于有原件时检查版本。未附原始邮件。 |
| checks/visits.csv、cadence.json、window.csv | 按原位置时刻作的窗口预分析。visits 是同一目标同一访问内位置时刻的算术均值，相对本目标首个访问均值，单位小时。window 是无噪声通量正弦在 532 组时刻上、128 个均匀初相下的抽样极差/完整极差分布。它只衡量取样覆盖，对噪声和检出率不做预测。 |
| checks/P1-417_geometry.csv | 经公开 17 个 SCI 象限头核验的 WCS 预测点。edge_px 负值为该象限外。16 点在界内，另 1 点在界外。后五帧几何可用不代表在图上找到了信号。没有读取这些帧的光度来挑选流程。 |
| checks/pilot_stamps.npz | 旧试验 39 份小图，键为目标_访问_dither 后接 _cube 或 _meta，供回归测试。旧测光采用无约束二次轨迹和简化孔径，和新程序的几何预测可略有差异。 |

所有 CSV 为 UTF-8。用字符串读入标识和 dither。原表是公开图像上的非独立测量。不要混合使用发现时选取的峰值、原 G 星等和重新拟合的 VIS 流量。

## 代码边界

- tools/plan.py 使用本包中的天测位置、时间和几何表重新生成计划。每个象限用 A 批单曝光位置标定线性变换。围绕每条弧各扩展 1.1 天，初估距边界至少 −40 像素或有已报组成帧就保留。种子使用投影加速度方向、约 0.1066 角秒/小时² × AU 的尺度，以及对以 AU 为单位的距离倒数 0.025±0.015 的弱约束，位置误差另加 0.010 角秒（平方和）。仅用于取图。第一批计划从早期 7,419 项增加为 7,486 项，原因包括边界余量从 30 像素扩大到 40 像素和轨迹模型更新。7,124 个内区预测不变。B 批 1,843 项，预计内区 1,766 个。覆盖不保证完备。
- tools/fetch.py 指向 https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/VIS_QUAD/ 之下的访问号和文件名。核查 206、字节范围、文件长度、EXTNAME、时间、数组类型及缩放。只试两个候选象限。outside_two_guesses 不足以排除在其他象限。边缘和缺失优先复核。若归档版式改变，先查原始产品再改偏移，不能忽略验证。每张长曝光按 7,315,678,080 字节、每个象限 2048×2066 计算。
- 缓存路径 run/cache/s61/目标_访问_dither.npz。新缓存内 sci、rms、flg 分别为图像、噪声及标志。xy 为原象限零基坐标，xy0 为切片原点，中心在数组中为 (x−x0,y−y0)，NumPy 索引用 [y,x]。sci_header 是完整象限头字符串。读取时 np.load(...,allow_pickle=False)。同名缓存只用于相同坐标、同版文件。保留 ETag、日志与代码版本。再运行只复用成功项。批量下载前检查磁盘和限速。发生 error 程序结束码 2，先查日志再补取缺项。
- 测试环境重读 P1-112 的 2 个真实位置共约 3.05 MB，6 请求/位置。旧快测 8 路并发、约 4 请求/位置，59 MB 约 70 秒。新版本额外核实两层头。切勿照搬旧版时间估算。61 行全批无重试传输上界约 14.31 GB，121 行约 28.1 GB，201 行约 46.4 GB。缓存小于传输，因为每次沿整行读完后才裁相邻列。可以按文件、象限及重叠行段合并请求，保留一致性检查。
- tools/cadence.py 不读星等。tools/replay.py 只针对旧缓存，严禁直接把它对所有新缓存的输出当最终科学结果。新测光程序、控制、统计与报告由执行者完成。

## 文献与对照

文献链接供执行时核实。下列论文和技术文档提供可借鉴方法，各巡天的光变率与亮度范围不能直接套用。

| 来源 | 重点 |
|---|---|
| [ESA · Euclid Ecliptic Survey](https://euclid.esac.esa.int/dr/dr1/expsup/Ch4.S4.SS3.html) | 2023 年 12 月的观测策略、相邻场重叠和 ROS 结构。 |
| [Euclid DR1 · VIS calibrated quadrant](https://euclid.esac.esa.int/dr/dr1/dpdd/visdpd/dpcards/vis_calibratedquadframe.html) · [IRSA 目录](https://irsa.ipac.caltech.edu/euclid-archive-documentation/data-products/) | 先读 SCI、RMS、FLG、时刻及零点关键词。自行核验 AB 单位，避免混淆 μJy 与 mJy。 |
| [Pöntinen 等 · EES 小行星与彗星](https://arxiv.org/abs/2612.13845) · [Irureta-Goyena 等 · EES 自转](https://arxiv.org/abs/2604.25652) | 仪器时刻、重复覆盖、伪检测、周期别名。后者利用 5–60 角秒/小时的长拖线。本样本约 0.07–0.54 角秒/小时，不能照搬拖线内时间切片。 |
| [Alexandersen 等 · OSSOS XII](https://arxiv.org/abs/1812.04304) | 65 颗的两夜局部光变，研究不同时窗，即便部分目标能估周期仍需长基线。 |
| [Ashton 等 · FOSSIL III](https://doi.org/10.3847/1538-4365/acda1e) | 一至四夜、371 颗中 29 颗见周期性。提醒将周期与一般光变分开，并评估亮度与形状推断的选择效应。 |
| [Bernardinelli 等 · DES I](https://doi.org/10.3847/1538-4365/acf6bf) · [开放全文](https://pure.port.ac.uk/ws/portalfiles/portal/81512045/Bernardinelli_2023_ApJS_269_18.pdf) | 第 2 节的场景建模及非检出像素是关键参考。DES 长时间跨度有利于打散自转相位，本研究必须保留真实时间相关性。 |
| [DES II · 696 颗的联合分析](https://arxiv.org/abs/2501.01551) | 更高层目标涉及颜色、H、动力学和群体分布。短弧单波段不能直接达到相同推断。 |
| [Sheppard 与 Jewitt · 2001 QG298](https://doi.org/10.1086/383558) · [Thirouin 与 Sheppard · 2013 FR28 等](https://arxiv.org/abs/2402.05269) | 振幅、双峰、谷形和多时段测光如何共同支持形状假说。 |
| [JWST 与 HST 极暗小天体联合研究](https://arxiv.org/abs/2609.09008) | 小样本空间成像、颜色和结构化大振幅曲线的互补价值。预印本按版本引用。 |
| [VanderPlas · Lomb–Scargle](https://arxiv.org/abs/1703.09824) · [BH 与 BY](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html) · [Monte Carlo p 值](https://pubmed.ncbi.nlm.nih.gov/21044043/) | 窗函数、周期搜索、检验依赖、误报与模拟尾部。 |
| [项目历史报告](https://github.com/Atlantis138/euclid-ees-tno/blob/main/archive/euclid-ees/PHASE1_REPORT.md) · [测量约定](https://github.com/Atlantis138/euclid-ees-tno/blob/main/docs/CONSTRAINTS.md) | 原搜索方案、反例、起始时间版本和选择条件。 |

原搜索的 phase1_tracks.json 和 phase1_vet.json 在取用时的 Git blob 分别为 764069fdfe91cd30eb43650b19fbe3a7dc6c43f7 与 9cac29f6c3a111f0b97717aabf968dbfb764af4c。重跑时记录所用仓库提交和变动。公开发表或对外发文前，另与负责人和合作方确认数据、贡献、署名以及 Euclid/IRSA 致谢要求。
