# P1-574 的 Subaru 历史找回

2026-12-10 · Euclid EES 后续研究

## 结论

在 Subaru/HSC 2020-10-15、16、17 UTC 的实际 r2 科学图像中，找回了一颗与 P1-574 一致的运动天体。每夜的两组不重叠曝光都可见同一运动点源，逐夜测得约 24.2 等。它以约 2.9″/h 向西南移动，并与 2023 年 Euclid DET 和 DECam 候选位置形成约 3.2 年的联合观测弧。当前证据支持历史找回，P1-574 仍使用项目内部编号。SkyBoT 和 JPL 位置比对均无匹配，尚未提交 MPC 或获得正式编号。

使用联合轨道搜索了 2019-10-02 的实际 HSC 图像。靠近预报的强峰呈扩展残差，暂未取得可入轨测量。为 2021 年生成了逐夜星历，当前未取得该年经过核验的 Subaru 科学像素。

## 2023 年短弧与回推

输入为 [11 个 Euclid VIS DET 测量](../data/single_phase1.json)及[一次 DECam r+i 堆叠位置](../data/decam_pilot.json)。同一 Euclid 观测组内共享 10 mas 方差项，单帧误差沿用原有经验误差和参考源散布模型。DECam 采用原案的 74 mas 天体测量误差并另加 50 mas 方差项。采用报告区间中点 01:33 UTC，完整试过两端 01:20 和 01:46。单次曝光与 Euclid 堆叠共享像素，堆叠仅用于替换短弧的系统误差试验。

在 ICRF 中拟合接收时刻方向，对目标发射时刻迭代光行时。Euclid 使用 Horizons 太阳系质心向量，地面站使用 DE440s 地球位置加台站位置。长期传播积分太阳与四颗巨行星的引力，星历使用 DE440s。速度剖面的历元在 2023 年 Euclid 的平均发射时刻附近。径向速度指日心速度在首个 Euclid 视线上的分量。用正的日心束缚能条件筛选，即比机械能为负。近抛物线的边缘节点用来扩大覆盖。位置样本使用给定径向速度时的测量协方差，均匀速度网格没有种群概率含义。计算忽略内行星直接摄动和非引力项。 [DE440](https://doi.org/10.3847/1538-3881/abd414) · [短弧轨道方法](https://doi.org/10.1086/316868)

零径向速度的距离分量为 **43.093 ± 0.073 AU**，χ² = 13.92，固定径向速度的自由度为 19。径向速度从约 −4.52 到 +4.52 km/s 时，短弧拟合优度几乎没有变化。2020-10-16 11:00 UTC 的零径向速度预报为 RA 9.922677°、Dec +4.692492°。有界剖面中心从 RA 9.703940° 到 10.111879°，Dec 从 +4.598331° 到 +4.773864°。叠加位置替代 DET 时，零径向速度预报移动约 182″。误差模型、参数剖面与预报均保留。 [轨道图](results/orbit.png) · [星历](results/ephemeris.csv) · [拟合数据](results/orbit.json)

以同一套短弧流程拟合原 DECam 试验的两个已知天体。2020-10-16 的轨道剖面距 Horizons 已知位置最近分别约 50″ 和 17″。这两个对照支持使用宽搜索横截面。另在 2013 SE106 的已知位置发起 HSC 图像对照，参与模板差分的有效像素不足。 [轨道对照](results/orbit_validation.json) · [HSC 图像对照](results/se106_control.json)

## 2020 年实际图像与覆盖

通过 HSCLA2020 的 HTTPS 裁切接口取得 hscPipe v8 单次访问 warp。DAS 查询使用归并滤镜 HSC-R，科学选择使用 FITS 物理滤镜 r2。核对曝光长度、图像与掩码 WCS、零点、覆盖和 SHA-256。FITS 的 `DATE-AVG` 是 TAI 中点，转换到 UTC 后再传入轨道。每次访问只在一个有效裁片里计权。

| UTC 日期 | 下载的 150 s 访问 | 宽区差分搜索中的访问 | 最终峰测位使用访问 |
|---|---:|---:|---:|
| 2020-10-15 | 24 | 24 | 23 |
| 2020-10-16 | 8 | 6 | 5 |
| 2020-10-17 | 7 | 7 | 6 |

原档案普查的 57 张是候选视场覆盖计数。实际成功下载的十个裁片在这三夜共有 39 个不同的 150 s 访问，其中 37 个在至少一个裁片产生合格差分像素。上述计数还排除了 30 s 曝光。档案同时在相同请求中返回了 10 月 14 日的访问，差分模板可以使用其中有有效像素的部分。另有七个外围裁片收到 HTTP 503。宽区扫描使用约 211 万个 0.45″ 间距网格点，其中 361,614 个至少两夜各有三帧，有效面积 **20.34 平方角分**。轨道走廊覆盖不完整。 [访问与校验和](results/visits.csv) · [下载记录](results/archive/downloads.json) · [外围请求失败记录](results/archive/failed_tiles.csv) · [覆盖图](results/search.png)

## 多夜识别和独立核验

先去除标记坏像素，使用实图像里的高信噪比近圆源估计视宁度，平滑到共同的 1.2″ 尺度。少星帧使用该批典型估计。对每张图用其他夜的同天区像素做静止模板，进行差分和高斯匹配滤波。用图像及搜索网格里的 MAD 缩放噪声。每个位置按轨道族预报位移采样，使用相同访问信息而不重复使用重叠裁片。 [预设搜索判据](SEARCH_PROTOCOL.md) · [数字跟踪方法](https://doi.org/10.1088/0004-6256/150/4/125)

宽区搜索中目标联合经验 S/N 为 **27.8**，分夜为 **21.5、11.7、10.6**。这是相关背景下的检测统计量。初步门槛通过的 42 个相邻网格点聚成三个分离峰。第二峰第三夜消失，且第二夜明显扩展。第三峰缺少第三夜覆盖，前两夜的差分形状也宽于目标 PSF。扩至外围裁片后重新测位，主峰在 35 帧上复现，拟合仍使用先前核心区独立重测的 34 帧。旋转运动方向的六组空白对照产生 588 个通过初步门槛的网格点，说明单靠初筛报告显著性会得出错误结论。六组旋转均无三夜各达到 S/N 4 的轨迹。真实运动网格中有 13 个相邻三夜网格点达到此条件并满足联合门槛，其中 11 个同时通过事后对称应用的通量和符号一致性检查。轨迹和模板间相关，这些计数不能换算为全局误报概率。 [搜索统计](results/search.json) · [宽区峰 2](results/wide-vet/peak-2.png) · [宽区峰 3](results/wide-vet/peak-3.png) · [宽区曝光分组](results/wide-vet/vet.json)

目标信号在每夜两组互不重叠的曝光中可见。静止天空模板在目标处没有相应点源。对已知天体的外部查询中，SkyBoT 最近返回的对象离目标约 127″，JPL 二次传播返回的最近对象约 122″，两者均为 2003 SD410，移动速度也与目标相差一个量级。像素级注入将移动高斯源加进真实 warp，之后重做差分和匹配。在已具合格多夜覆盖的位置，24.36 等恢复 40/40，25.00 等恢复 36/40。注入仅在已覆盖网格内，假源采用高斯 PSF 且未额外模拟源泊松噪声。 [三夜图像](results/peak-1.png) · [曝光分组](results/vet.json) · [已知天体查询](results/known_object_check.json) · [像素注入](results/injections.json)

| 有效中点 UTC | RA（ICRF，°） | Dec（ICRF，°） | 访问 | PSF r2（AB） |
|---|---:|---:|---:|---:|
| 2020-10-15 11:59:50.068 | 9.947376615 | +4.706036902 | 23 | 24.22 |
| 2020-10-16 12:56:44.177 | 9.928820625 | +4.698144429 | 5 | 24.23 |
| 2020-10-17 10:37:11.669 | 9.912793784 | +4.691320392 | 6 | 24.16 |

表中位置来自核心区的差分堆叠。小数位用于复算，精度由误差模型给出。Gaia DR3 自行传播后，每夜有 3–4 个独立参考星，HSC 相对 Gaia 的中值东偏移 −0.005″ 至 +0.023″，北偏移 +0.030″ 至 +0.043″。这里保留原 warp 坐标，在联合拟合中给 Subaru 逐夜 0.08″ 及跨夜共用 0.04″ 的误差项。PSF 自由拟合与宽区固定模板光度相差约 0.15 等。宽区值 24.34 与原 DECam 的 24.36 一致。 [逐夜测位](results/subaru_astrometry.csv) · [Gaia 定标检查](results/gaia_wcs.json)

## 2020–2023 轨道关联

联合解为 χ² = **14.81 / 24 自由度**。三个 Subaru 夜的计算减观测最大矢量残差为 0.021″，逐夜留出误差约 0.023″、0.028″、0.091″。去掉 DECam 后，Euclid+Subaru 独立预报 DECam 的位置，与原峰相差约 0.25″。这几项检验使用了同一发现匹配，留出结果用于检验轨道的预测一致性。

日心密切轨道的半长轴 **42.95 ± 0.13 AU**，偏心率点估计 **0.014**，黄道倾角 **0.506°**。偏心率在零附近，条件采样标准差约 0.017，离开 DECam 后点估计变为 0.047。半长轴对应替代解为 42.85 AU。倾角等结果应结合观测系统误差解读。这条弧支持一颗低倾角的海王星外天体，动力学分类仍然开放。 [联合轨道和误差模型](results/linked_orbit.json) · [残差与轨道抽样](results/linked_orbit.png) · [回推星历](results/linked_ephemeris.csv)

## 2019 年和 2021 年

2019-10-02 09:00 UTC 的联合预报为 RA 9.007314°、Dec +4.298004°，形式长轴 1σ ≈ 9.34″。去掉 DECam 时该历元的位置沿长轴偏约 21″。已下载对应的 14 个 60 s r2 warp。差分选取相隔至少 85 分钟的曝光作为静止背景，预报中心有 7 张可用帧。搜索窗口沿长轴 ±37″、横向 ±3″。最高残差点过亮且组间不平衡。在看过图像后增加与 2020 年亮度相容、两组信号一致的探索性筛选，仍受明亮源扩展残差影响。没有可信点源作为新历元纳入拟合。这个结果也不足以给出完整的排除深度。 [2019 搜索图](results/epoch_2019.png) · [2019 结果](results/epoch_2019.json)

2021-10-16 11:00 UTC 预报约为 RA 11.1291°、Dec +5.2142°，形式长轴 1σ 约 4.6″。HSCLA2020 的在册公开处理数据截至 2020 年，SMOKA 从本环境返回 HTTP 503。2021 年的 Subaru 图像覆盖仍待核实，未得到该年科学图像。 [HSCLA 数据范围](https://hscla.mtk.nao.ac.jp/doc/available-data-hscla2020/) · [2021 年逐夜星历](results/ephemeris_2021.csv)

## 复算与致谢

[复算说明](REPRODUCE.md)提供图像请求参数、环境、完整网格生成方式。HSCLA 档案账号凭据仅在 HTTPS 请求时从环境读取。研究数据只保留访问编号、观测元数据、图像校验和、拟合数据和派生图表。原始裁片可按清单从档案重新获取。

This work is based in part on data from the Hyper Suprime-Cam Legacy Archive (HSCLA), which is operated by the Subaru Telescope. The original data in HSCLA was collected at the Subaru Telescope and retrieved from the HSC data archive system, which is operated by the Subaru Telescope and Astronomy Data Center at the National Astronomical Observatory of Japan. The Subaru Telescope is honored and grateful for the opportunity of observing the Universe from Maunakea, which has cultural, historical and natural significance in Hawaii. This work makes use of software developed for the Vera C. Rubin Observatory. We thank the observatory for making its code available as free software. [HSCLA 致谢](https://hscla.mtk.nao.ac.jp/doc/acknowledgement-hscla2020/)
