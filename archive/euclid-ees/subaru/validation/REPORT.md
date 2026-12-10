# P1-574 独立跨历元验证

2026-12-10 · Euclid EES

**冻结轨道预测到了此前未参与拟合的 2020 年 10 月 14 日 Subaru 位置与运动。** 差分测位相对预测偏 0.023″，三小时多内的实测二维速度与预报相符。两组互不重叠的曝光均测得 r2 ≈ 24.34。新的观测与已知天体身份无匹配，纳入了新的联合解。2024–2025 年 DECam 和多个较早 CFHT 历元取得了实际图像，未提供额外可信位置。2021 年 Subaru 的覆盖及有效深度仍待确定。 [快览与图表](./) · [首次 Subaru 找回](../)

## 冻结与独立性

先创建冻结提交，再请求本阶段科学图像。固定了原始状态向量、拟合协方差、六个替代轨道解、软件、DE440s 内核校验和及阈值。旧解只含 2023 年 Euclid 加 DECam 以及 2020 年 10 月 15–17 日 Subaru 的位置。9–14 天间隔的早期 CFHT 粗星历及每两天的 2021 和 2024–2025 星历用于档案预筛。每个候选曝光另按实际 UTC 中点和台站计算地形中心视线及位置协方差。搜索窗口取 3.44 个标准差的二维椭圆（名义 99.73%），加每轴 0.25″ 的外部 WCS 地板。窗外替代轨道中心作压力测试。 [冻结判据](PROTOCOL.md) · [冻结轨道](results/frozen_orbit.json) · [档案预筛星历](results/frozen_ephemerides.csv)

## Subaru 2020 年 10 月 14 日

上一阶段在中央小裁片上看不到这一夜的有效像素。用冻结轨道推到 14 日后，目标靠东，落在 `core03` 与 `core01` 的有效区。在 `core03` 确认 24 次 150 秒 r2 访问，22 次进入主差分测位。目标位置缺少可用的其他日期模板，改用相隔至少 85 分钟的同夜曝光做静止背景，同一运动点源在参考帧中已移开约 4″ 或更多。实际像素的直接移位搜索也在名义中心附近出现同一峰。两种分析都使用冻结星历。 [完整覆盖清单](results/hsc/previous_warp_coverage.json) · [其他日期模板试验](results/hsc/oct14_other_date_control.json)

最终差分峰的联合经验 S/N **26.08**，交错组分别为 **22.33、22.04**。两组各用 11 张，无共同的科学曝光。模板由同批次不同时段构建，可能共享参考像素。模板中目标中心没有点源，局部背景中的扩展光在差分后消除。差分之外，还在 21 张单帧上测量了位置。3.37 小时内速度为东向 **−2.730″/h**、北向 **−1.155″/h**，冻结预报分别为 **−2.725″/h、−1.148″/h**。单帧拟合跨约 10″ 实际天区，检验了运动方向和幅度。旋转或平移的少量伪轨迹不足以估计全局误报率。 [分组图像](results/hsc/hsc_holdout_stamps.png) · [单帧位置](results/hsc/hsc_per_visit_astrometry.csv) · [速度图](results/hsc/hsc_motion.png)

| 量 | 测量 |
|---|---:|
| 有效中点 UTC | 2020-10-14 11:37:20.792 |
| RA（ICRF） | 9.9655799348° |
| Dec（ICRF） | +4.7137744512° |
| r2 AB | 24.341 |
| 差分 PSF FWHM | 1.07″ |
| 冻结预报减测量（东、北） | +0.02318″、+0.00047″ |

SkyBoT 最近的已知天体距目标 102″，JPL 最近结果距 107″。两者都是 2020 SY52，其表观速度约为目标的十倍。用 0.08″ 逐夜误差及四个 Subaru 夜共享的 0.04″ 误差重新联合拟合，χ² 为 **14.84 / 26 自由度**，日心半长轴 **42.96 ± 0.11 AU**。弧段向前延长近一天。此次使用了不同夜的图像，同一望远镜及 hscPipe 的标定存在共因，误差模型保留共享项。轨道和编号仍为项目内结果。 [差分数据](results/hsc/oct14_difference.json) · [身份排查](results/hsc/identity.json) · [重拟合](results/refit.json)

## DECam 2024–2025 年

NOIRLab 返回 2024 年 1,968 行、2025 年 981 行 InstCal 档案产品。先按此目标的实际时刻筛去远离的指向，再按曝光去掉不同缩减版本、图像和掩码等重复条目。对 53 次曝光查逐 CCD FITS 头，44 次有 CCD 接触含余量的预测窗。共下载 49 个 CCD 科学图像及掩码裁片。接触窗口的 CCD 边缘、缝隙、坏像素继续用下载的科学像素核实。2024 年 10–12 月、2025 年初和 2025 年 6 月分开评估。 [曝光预测与指向](results/archive/decam-exposures.json) · [CCD 选择与曝光编号](results/decam/jobs.json) · [r、i 图像清单](results/decam/pixels-all-ri.json)

在去背景图做逐帧 PSF 匹配滤波，以 Legacy Surveys DR10 的近邻参考星定零点、测平移，并遮去静止源中心。颜色压力测试以目标 g−r = 0.65、r−i = 0.25、r−z = 0.40 换算为等效 r。搜索同一标准化轨迹参数在不同夜的预报位置，评估正负 5″、10″、15″ 的平移对照。匹配样本注入涵盖有、无有效像素的窗口位置。这个近似注入估计给定模型形状的灵敏度，没有向原像素加泊松噪声。形式点源深度仍受局部扩展光及测光误差影响。 [NOIRLab 档案 API](https://astroarchive.noirlab.edu/api/docs/) · [Legacy Surveys DR10](https://www.legacysurvey.org/dr10/) · [r、i 校准记录](results/decam/ri_calibration.json)

仅用 r、i 时，2024 年 16 次参与曝光的中位 5σ 深度为 **r ≈ 24.31**。到 24.36 等时，联合和两组门槛共通过 **143 / 2,523** 个注入位置。最高过初筛的峰由个别曝光主导，在实际图像和 Legacy Surveys 参照图中可归因于扩展静止源和亮星光晕。2025 年初七次曝光的中位组合深度为 **r ≈ 23.64**，六月四次的估计更浅，两组各自没有恢复 24.36 等的注入源。因深度和局部背景限制，这些观测尚不能排除冻结轨道。 [2024 r、i 搜索](results/decam/decam-2024-season.png) · [峰值复查](results/decam/decam-2024-season-stamps.png) · [完整 r、i 统计](results/decam/ri_imaging.json)

纳入 g、z 的 2024 年合并清单有 29 个曝光，形式中位 5σ 深度 r ≈ 24.42。在扩大静止源遮罩的探索性复核中，形式中位深度约 24.58，24.36 等的注入有 **662/2,523（26%）** 通过联合及两组门槛。原先被亮星主导的峰明显减弱。保留的弱候选在 20 张有有效样本的图里有 19 个正通量，联合经验 S/N **8.06**，两组为 5.31 和 5.97。六组平移对照都没有通过两组阈值的峰。对照数量有限，且当地背景有空间相关，不能把这些计数当作全局概率。

把弱候选沿轨道重新做独立日期分组堆叠。共同 r 模板的差分质心约与搜索位置相符，两个日期组的自由 PSF 光度相差约 1.4 等。使用与每张 DECam 图滤镜一致的 Legacy Surveys 模板后，固定形状的 r 等效亮度约 24.29，但自由宽度拟合达到 2.83″ 的上界，明显大于堆叠设定的 1.75″，而且模板在近旁也含明显扩展光。将它保留为待核验的 2024 候选，暂不纳入轨道。滤镜一致与共同 r 模板两套结果均归档。加上 g、z 后，2025 年 1 月的组合深度约 23.76，6 月约 20.81，仍不足以排除该轨道。2022 年另作 DECam 预筛，重叠指向的 InstCal 科学产品曝光均短于 90 s，本轮资源优先用于 2024–2025 年图像。 [全滤镜统计](results/decam/all/imaging.json) · [扩大遮罩统计](results/decam/halo/imaging.json) · [共同 r 模板](results/decam/halo/decam_peak_stacks.png) · [滤镜匹配模板](results/decam/multiband/decam_peak_stacks.png) · [深度和注入对照图](results/epoch_sensitivity.png)

## 更早的 CFHT 与 Subaru

从 CADC 检索 MegaPrime 已处理图像，并使用 SODA 裁切科学像素。2003–2006 年形式长轴覆盖 0.6–0.9° 的量级，只搜索中心附近约 ±180″ 的宽区，因覆盖小和亮静止源残差没有排除力。2003 年打过门槛的峰是相邻静止源，2004 年一组是亮源延伸光、另一组缺静止模板。2010 年首先搜索四个 410 秒 i 成像的名义中心附近，裁片只覆盖长轴预测的一部分，未达到两组都有已定标有效像素的要求。2011–2012 年 CADC 分年重试超时，查询状态与实际无数据分开。 [CADC 搜索日志](results/archive/query_log.json) · [CFHT 早期裁片](results/cfht/download-2003-2006.json) · [2010 统计](results/cfht/2010_imaging.json)

2015 年可用像素多在窗口边部。2016 年的显著组合峰过亮，且信号主要来自单一曝光。2017 年 11 月 22 日的一个点源与 12 月 23 日的信号初步组成两夜峰。后者邻近明亮静止源，其中心亮度和形状不能独立复现前一夜结果。未将这两个位置纳入轨道。2017 年形式匹配样本注入 4,621/5,000 通过联合阈值，但平移对照也频繁过阈值，宽带转 r 与静止源翅膀进一步限制其否定意义。 [CFHT 2015–2017 统计](results/cfht/2015_2017_imaging.json) · [2017 双夜图像](results/cfht/cfht-2017-season-stamps.png)

2019-10-02 属上一阶段已看过的场，复测只用于检查系统误差。直接滤波仍由明亮扩展结构主导，与此前差分结论一致，未取得新位置。2021 年的 HSCLA 在册数据主要截至 2020 年，CADC 的 Subaru/HSC 镜像查不到 2021 年，SMOKA 在本环境返回 HTTP 503。HSC-SSP 裁切接口另需认证，未取得该年可用像素。HSCLA 在 2021 年秋的预测位置有时会返回 warp，但头信息显示它们属于 2016、2019 或 2020 年。对更早探查中出现的 2016 年 8 月及 2020 年 5 月访问，按这些访问的真实日期重算 P1-574 位置并重新请求裁片，均未在相应位置取得同期 warp。 [HSCLA 探查](results/archive/hscla-probes.json) · [按真实日期复查](results/archive/hscla-exact-prior-probes.json) · [2019 复测](results/hsc/subaru-2019-season.png) · [2021 CADC 查询](results/archive/subaru-2021.json) · [HSCLA 数据范围](https://hscla.mtk.nao.ac.jp/doc/available-data-hscla2020/)

## 数据与复算

[复算记录](REPRODUCE.md)列出脚本命令、数据接口和版本。未将未获验证的峰或无覆盖历元写成目标位置。观测数据来自 Subaru Telescope 运营的 HSCLA、NOIRLab Astro Data Archive、CADC 以及 Legacy Surveys DR10。Subaru Telescope 由日本国立天文台运营，感谢在具有文化、历史和自然意义的 Maunakea 开展观测的机会。HSCLA 使用 Vera C. Rubin Observatory 发布的软件。 [HSCLA 致谢](https://hscla.mtk.nao.ac.jp/doc/acknowledgement-hscla2020/) · [CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/)
