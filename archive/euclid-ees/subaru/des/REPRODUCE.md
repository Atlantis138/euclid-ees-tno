# DES 图像搜索和轨道复算

在本目录运行。使用 [Subaru 阶段的 Python 依赖](../REPRODUCE.md) 与 JPL DE440s。DES、Legacy Surveys 的查询使用公开端点。其余 Subaru、Euclid、DECam 和 CFHT 的测位与复算输入见[上一阶段](../validation/REPRODUCE.md)。

## 科学裁片、初筛和注入

`results/preimage_ccd_plan.json` 与 `results/frozen_orbit.json` 是首次读取科学像素前冻结的输入。默认用保存的产品 MD5 和 CCD 清单复算，保留当时的 archive 版本。移除工作目录的 `jobs.json` 会按冻结计划重新查询公开产品，档案响应可能变化。 `results/observations.csv` 可用于核对科学和掩码产品以及裁片校验和。

```bash
export OPENBLAS_NUM_THREADS=1
des_work=/tmp/p1574-des
mkdir -p "$des_work"
curl -fL https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp -o "$des_work/de440s.bsp"
cp results/jobs.json "$des_work/jobs.json"
for year in 2018 2016 2013 2015; do
  python code/fetch.py --work "$des_work" --year "$year"
  mkdir -p "$des_work/analysis-$year"
  cp "results/analysis-$year/reference.npy" "$des_work/analysis-$year/reference.npy"
  python code/scan.py --work "$des_work" --out "$des_work/analysis-$year" --year "$year"
done
for year in 2018 2016 2013; do
  python code/inject.py --work "$des_work" --analysis "$des_work/analysis-$year" --year "$year"
done
for year in 2018 2016; do
  python code/measure.py --work "$des_work" --analysis "$des_work/analysis-$year" \
    --out "$des_work/difference-$year" --year "$year"
done
```

`measure.py` 调用同波段 Legacy DR10 切图。切图中心四舍五入到 0.001° 后再重采样到完整精度的位置。报告中 2016/2018 盲搜差分记录保留了首轮用精确中心取得的切图测量。公开服务更新、重采样与局部背景可产生小幅结果变化。若只需重算轨道，直接使用已发布的 `results/difference-*/measurements.json` 可避免这些差异。

## 互相留出与联合拟合

```bash
d16=results/difference-2016/measurements.json
d18=results/difference-2018/measurements.json
python code/holdout.py --kernel "$des_work/de440s.bsp" --jobs "$des_work/jobs.json" \
  --train "$d16" --exclude-exposure c4d_161118_023827 --test "$d18" --out "$des_work/fit-2016"
python code/holdout.py --kernel "$des_work/de440s.bsp" --jobs "$des_work/jobs.json" \
  --train "$d18" --exclude-date 2018-09-09 --test "$d16" --out "$des_work/fit-2018"
python code/holdout.py --kernel "$des_work/de440s.bsp" --jobs "$des_work/jobs.json" \
  --train "$d16" --train "$d18" --exclude-exposure c4d_161118_023827 \
  --exclude-date 2018-09-09 --exclude-date 2018-11-07 --test "$d16" "$d18" --out "$des_work/joint"
python code/identity.py --measurements "$d16" "$d18" --out "$des_work/identity.json"
python code/summarize.py --work "$des_work" --out "$des_work"
```

```bash
for year in 2013 2015 2016 2018; do
  case "$year" in
    2016) fit=fit-2018 ;;
    2018) fit=fit-2016 ;;
    *) fit=joint ;;
  esac
  python code/measure.py --work "$des_work" --analysis "$des_work/analysis-$year" \
    --out "$des_work/forced-$year" --year "$year" --peak-file "$des_work/$fit/predict-$year.json"
done
```

## 其他档案的固定位置统计

`prior_work` 指向[上一阶段复算](../validation/REPRODUCE.md)的目录。这里使用先前已下载的科学裁片，以及相应视场的静止源表。旧轨道附近裁片未覆盖新预报的情况应在报告中记录为缺少可用像素。

```bash
prior_work=/tmp/p1574-holdout
python code/revisit.py --kernel "$des_work/de440s.bsp" --orbit "$des_work/joint/refit_state_source.json" \
  --site decam --work "$prior_work/decam" --catalog "$prior_work/decam-all/static_catalog.npy" \
  --years 2024 2025 --out "$des_work/revisit-decam.json"
python code/measure.py --work "$prior_work/decam" --analysis "$prior_work/decam-all" \
  --catalog "$prior_work/decam-all/static_catalog.npy" --out "$des_work/forced-2024" \
  --year 2024 --peak-file results/predict-2024.json --common-fwhm 2.1 --stack
python code/revisit.py --kernel "$des_work/de440s.bsp" --orbit "$des_work/joint/refit_state_source.json" \
  --site cfht --work "$prior_work/cfht" --catalog "$prior_work/cfht-search/static_catalog.npy" \
  --predictions ../validation/results/archive/cfht-exposures.json \
  --years 2015 2016 2017 --out "$des_work/revisit-cfht.json"
```

## CFHT 扩展到 2004 年

独立留出的 CFHT 科学帧使用 DES 中间轨道重新定中心。可在运行 CADC 查询前固定中间轨道的文件校验和，或直接使用已发布的逐曝光清单。下载记录保留每张裁片的哈希和裁片坐标。`reference.npy` 是相应的 Legacy 星表子集。

```bash
cfht_work="$des_work/cfht-new"
cfht_meta="$des_work/cfht-meta"
python code/cfht_followup.py --kernel "$des_work/de440s.bsp" --orbit results/joint/refit_state_source.json \
  --years 2003 2004 2006 2010 2015 2016 2017 --out "$cfht_meta"
cfht_exposures=results/cfht-exact-exposures.json
python ../validation/code/cfht.py --predictions "$cfht_exposures" \
  --work "$cfht_work" --oldest 2003 --newest 2017 --max-radius 75 --near-center
for year in 2003 2004 2006 2010 2016 2017; do
  mkdir -p "$cfht_work/analysis-$year"
  cp "results/cfht/analysis-$year/reference.npy" "$cfht_work/analysis-$year/reference.npy"
  python code/scan.py --site cfht --predictions "$cfht_exposures" --work "$cfht_work" \
    --out "$cfht_work/analysis-$year" --year "$year"
done
for year in 2003 2004 2017; do
  python code/measure.py --site cfht --predictions "$cfht_exposures" --work "$cfht_work" \
    --analysis "$cfht_work/analysis-$year" --out "$cfht_work/difference-$year" \
    --year "$year" --common-fwhm 1.45 --stack
done
cp -r "$cfht_work/analysis-2010" "$cfht_work/header-2010"
python code/scan.py --site cfht --predictions "$cfht_exposures" --work "$cfht_work" \
  --out "$cfht_work/header-2010" --year 2010 --cfht-header
python code/measure.py --site cfht --predictions "$cfht_exposures" --work "$cfht_work" \
  --analysis "$cfht_work/header-2010" --out "$cfht_work/difference-2010" \
  --year 2010 --cfht-header --common-fwhm 1.6 --stack
```

2003 年补充 g 图可用 `../validation/code/cfht.py` 的 `download(row, work, 75)` 接口获取。取曝光清单中年份为 2003、滤镜为 g 的八个产品，然后使用 `scan.py --site cfht --bands g --year 2003 --cfht-header`。2010 年的大裁片复查复用下载程序，输入为 [140″ 下载计划](results/cfht/large-2010/cfht-2010-large-crops.json)。扫描时仍用原始逐曝光清单的轨道误差，裁片请求半径仅用来增大视场。

使用已发布的质心复算可锁定差分模板和像素选择。以下命令保留 2017 年作留出，再加入 2017 年测位，继续把 2003 年作留出。2004 年 7 月和其中一张 9 月帧的差分不足，未纳入拟合。

```bash
cf04=results/cfht/difference-2004/measurements.json
cf17=results/cfht/difference-2017/measurements.json
cf03=results/cfht/difference-2003/measurements.json
common=(--kernel "$des_work/de440s.bsp" --jobs results/jobs.json \
  --baseline results/joint/refit_state_source.json --train "$d16" --train "$d18" --train "$cf04" \
  --exclude-exposure c4d_161118_023827 --exclude-exposure 761461p \
  --exclude-date 2018-09-09 --exclude-date 2018-11-07 --exclude-date 2004-07-14)
python code/holdout.py "${common[@]}" --test "$cf17" --out "$cfht_work/fit-2004"
python code/holdout.py "${common[@]}" --train "$cf17" --test "$cf03" --out "$cfht_work/fit-joint"
python code/identity.py --skybot-only --measurements "$cf04" "$cf17" --out "$cfht_work/identity.json"
for entry in "2004-09-12 $cf04" "2003-11-22 $cf03"; do
  read -r night measures <<< "$entry"
  python code/motion.py --kernel "$des_work/de440s.bsp" --orbit results/joint/refit_state_source.json \
    --measurements "$measures" --night "$night" --out "$cfht_work/motion-$night.json"
done
python code/revisit.py --kernel "$des_work/de440s.bsp" --orbit "$cfht_work/fit-joint/refit_state_source.json" \
  --site decam --work "$prior_work/decam" --catalog "$prior_work/decam-all/static_catalog.npy" \
  --years 2024 2025 --out "$cfht_work/revisit-decam.json"
python code/measure.py --work "$prior_work/decam" --analysis "$prior_work/decam-all" \
  --catalog "$prior_work/decam-all/static_catalog.npy" --out "$cfht_work/forced-2024" \
  --year 2024 --peak-file results/cfht/predict-2024.json --common-fwhm 2.1 --stack
```
