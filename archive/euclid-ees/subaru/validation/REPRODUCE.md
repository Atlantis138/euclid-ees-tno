# 复算独立验证

在此目录运行。与[上一阶段](../REPRODUCE.md)使用相同 Python 3.12 依赖及 DE440s 内核。先生成冻结记录，然后请求科学像素。HSCLA 请求使用在环境中配置的 `HSCLA_USERNAME` 和 `HSCLA_PASSWORD`。NOIRLab、CADC、Legacy Surveys 与 JPL 使用公开接口。

```bash
export OPENBLAS_NUM_THREADS=1
holdout_work=/tmp/p1574-holdout
previous_work=/tmp/p1574-previous
mkdir -p "$holdout_work"
curl -fL https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp -o "$holdout_work/de440s.bsp"
python code/frozen.py --kernel "$holdout_work/de440s.bsp" --out "$holdout_work/frozen"
cmp "$holdout_work/frozen/frozen_orbit.json" results/frozen_orbit.json
for archive in decam cfht subaru; do
  python code/archive.py --mode "$archive" --kernel "$holdout_work/de440s.bsp" --out "$holdout_work/meta"
done
python code/archive.py --mode cfht --years 2009 2010 2011 2012 2013 2014 \
  --kernel "$holdout_work/de440s.bsp" --out "$holdout_work/meta"
python code/archive.py --mode decam --years 2022 --kernel "$holdout_work/de440s.bsp" --out "$holdout_work/meta"
python code/hsc_archive.py --out "$holdout_work/hscla-probes.json"
python code/hsc_archive.py --out "$holdout_work/hscla-exact-prior-probes.json" --kernel "$holdout_work/de440s.bsp" \
  --visit-dates 2020-05-25 2020-05-26 2020-05-27 2020-05-28 2016-08-26 2016-08-27
```

档案缓存可变化，发布的 [查询日志](results/archive/query_log.json) 保留了实际 SQL、请求结果和候选曝光预测。若需要精确复现当次范围，可直接使用 `results/archive/` 中的曝光清单。主阶段的冻结结果无需引入重新拟合的参数。

## 2020 年 10 月 14 日 Subaru

将上一阶段复算的 `warps/core03/` 放在 `previous_work`。若只需生成图像与新测位，可只下载该裁片。若要复测 2019 年或生成所有裁片的覆盖摘要，还需上一阶段的相应 `warps/` 及 `linked-warps/`。

```bash
python ../code/fetch.py --tiles ../results/tiles.csv --tile-prefix core03 --out "$previous_work/warps"
python code/hsc_holdout.py --previous-work "$previous_work" --kernel "$holdout_work/de440s.bsp" --out "$holdout_work/hsc"
mkdir -p "$holdout_work/oct14-only/core03"
python - "$previous_work" "$holdout_work" <<'PY'
import json
from pathlib import Path
import shutil
import sys
src = Path(sys.argv[1]) / "warps/core03"
dst = Path(sys.argv[2]) / "oct14-only/core03"
for f in src.glob("warp-*.json"):
    if json.loads(f.read_text())["utc"].startswith("2020-10-14"):
        shutil.copyfile(f, dst / f.name)
        shutil.copyfile(f.with_suffix(".fits"), dst / f.with_suffix(".fits").name)
PY
python ../code/epoch_search.py --warps "$holdout_work/oct14-only" --tile core03 \
  --ephemeris results/hsc/hsc-oct14.csv --night 2020-10-14 --major 1.1 --minor 1.1 \
  --out "$holdout_work/oct14-difference"
python code/hsc_motion.py --tile "$holdout_work/oct14-only/core03" \
  --kernel "$holdout_work/de440s.bsp" --out "$holdout_work/hsc-motion"
python code/imaging.py --site subaru --work "$holdout_work/hsc" \
  --predictions "$holdout_work/hsc/hsc-predictions.json" --out "$holdout_work/hsc-imaging"
python code/refit.py --kernel "$holdout_work/de440s.bsp" \
  --added results/accepted_astrometry.json --out "$holdout_work/refit"
python ../code/check_known.py --astrometry results/hsc/identity_input.csv --out "$holdout_work/identity.json"
```

## DECam 和 CFHT 像素搜索

2024–2025 年的 DECam 先处理 r、i，保留独立结果，再加入其余滤镜。扩大星光晕遮罩的结果是针对第一轮静止源污染复核的探索性分析，和原始筛选同时保留。

```bash
python code/decam.py --predictions results/archive/decam-exposures.json --work "$holdout_work/decam" --band ri
python code/imaging.py --site decam --work "$holdout_work/decam" --out "$holdout_work/decam-ri" --bands r i
python code/vet_image.py --site decam --group decam-2024-season --work "$holdout_work/decam" \
  --search "$holdout_work/decam-ri" --out "$holdout_work/decam-vet"
python code/decam.py --predictions results/archive/decam-exposures.json --work "$holdout_work/decam" --band gz
python code/imaging.py --site decam --work "$holdout_work/decam" --out "$holdout_work/decam-all"
python code/imaging.py --site decam --work "$holdout_work/decam" --out "$holdout_work/decam-halo" --halo-mask

python code/stack_peak.py --work "$holdout_work/decam" --search "$holdout_work/decam-halo" \
  --out "$holdout_work/stacks-multiband"
python code/stack_peak.py --work "$holdout_work/decam" --search "$holdout_work/decam-halo" \
  --out "$holdout_work/stacks-r" --r-template

python code/cfht.py --predictions results/archive/cfht-exposures.json --work "$holdout_work/cfht"
python code/cfht.py --predictions results/archive/cfht-exposures.json --work "$holdout_work/cfht-early" \
  --oldest 2003 --newest 2006 --max-radius 185 --near-center
python code/cfht.py --predictions results/archive/cfht-retry-exposures.json --work "$holdout_work/cfht-2010" \
  --oldest 2010 --newest 2010 --max-radius 220 --near-center
python code/imaging.py --site cfht --work "$holdout_work/cfht" \
  --predictions results/archive/cfht-exposures.json --out "$holdout_work/cfht-search"
python code/imaging.py --site cfht --work "$holdout_work/cfht-early" \
  --predictions results/archive/cfht-exposures.json --out "$holdout_work/cfht-early-search" --radius-cap 180
python code/imaging.py --site cfht --work "$holdout_work/cfht-2010" \
  --predictions results/archive/cfht-retry-exposures.json --out "$holdout_work/cfht-2010-search" --radius-cap 210
python code/vet_image.py --site cfht --group cfht-2017-season --work "$holdout_work/cfht" \
  --predictions results/archive/cfht-exposures.json --search "$holdout_work/cfht-search" --out "$holdout_work/cfht-vet"
```

公开结果包括实际科学裁片的校验和、产品与 CCD 标识、叠加统计和对照图。没有把档案账号凭据或原始科学 FITS 放入 Git。
