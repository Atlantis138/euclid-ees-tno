# 复算 P1-574 的 Subaru 搜索

从本目录运行。Python 3.12 的包版本见 `code/requirements.txt`。HSCLA 认证从 `HSCLA_USERNAME`、`HSCLA_PASSWORD` 环境变量读取。科学数据局部下载约 2.7 GB，建议用单独的工作目录保存临时文件和 FITS。网页与公开记录只包含派生产物、公开的星历与图像清单。

```bash
python3 -m venv /tmp/p1574-venv
source /tmp/p1574-venv/bin/activate
python -m pip install -r code/requirements.txt
export OPENBLAS_NUM_THREADS=1

subaru_work=/tmp/p1574-reproduce
mkdir -p "$subaru_work"/{orbit,wide,core,vet,link}
curl -fL https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp -o "$subaru_work/de440s.bsp"
sha256sum "$subaru_work/de440s.bsp"
cp -r results/horizons "$subaru_work/horizons"

python code/orbit.py --kernel "$subaru_work/de440s.bsp" --cache "$subaru_work/horizons" --out "$subaru_work/orbit"
python code/validate_orbit.py --kernel "$subaru_work/de440s.bsp" --cache "$subaru_work/horizons" \
  --orbit "$subaru_work/orbit/orbit.json" --out "$subaru_work/orbit_validation.json"
```

DE440s 下载校验和为 `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2`。缓存包含此次使用的公开的 Horizons 回包。2023 年的原始测量由脚本从上一级项目 `data/` 读取。

```bash
for tile in center20 core00 core01 core02 core03 core04 core05 core06 outer01 outer02; do
  if [ "$tile" = center20 ]; then
    python code/fetch.py --tiles results/tiles.csv --out "$subaru_work/warps" --tile-prefix "$tile" --variance
  else
    python code/fetch.py --tiles results/tiles.csv --out "$subaru_work/warps" --tile-prefix "$tile"
  fi
done
python code/search.py --warps "$subaru_work/warps" --orbit "$subaru_work/orbit/orbit.json" \
  --tiles center,core --out "$subaru_work/core" --controls
python code/search.py --warps "$subaru_work/warps" --orbit "$subaru_work/orbit/orbit.json" \
  --tiles center,core,outer01,outer02 --out "$subaru_work/wide" --controls -45 -30 -20 20 30 45
python code/vet.py --warps "$subaru_work/warps" --orbit "$subaru_work/orbit/orbit.json" \
  --search "$subaru_work/core/search_grid.npz" --tiles center,core --out "$subaru_work/vet"
python code/vet.py --warps "$subaru_work/warps" --orbit "$subaru_work/orbit/orbit.json" \
  --search "$subaru_work/wide/search_grid.npz" --tiles center,core,outer01,outer02 --out "$subaru_work/vet-wide"
python code/inject.py --warps "$subaru_work/warps" --orbit "$subaru_work/orbit/orbit.json" \
  --search "$subaru_work/wide/search.json" --grid "$subaru_work/wide/search_grid.npz" \
  --out "$subaru_work/injections.json"
python code/calibration.py --warps "$subaru_work/warps" --gaia results/gaia_reference.csv \
  --out "$subaru_work/gaia_wcs.json"
python code/check_known.py --astrometry "$subaru_work/vet/subaru_astrometry.csv" \
  --out "$subaru_work/known_object_check.json"
```

2020 年的宽区统计明确选择十个成功下载的裁片。可以使用 `results/tiles.csv` 补查七个收到 HTTP 503 的外围请求。搜索代码生成完整网格和每访问记录。公开的 [searched_points.npz](results/searched_points.npz) 保留至少两夜各有三帧的网格点，含原网格索引、参考位置、计数、S/N 与门槛。每个 FITS 的校验和见 [visits.csv](results/visits.csv)。档案重建裁片时可能改写头项，复查宜同时比较 WCS、访问号、曝光长度及 UTC。

```bash
python code/link.py --kernel "$subaru_work/de440s.bsp" --cache "$subaru_work/horizons" \
  --astrometry "$subaru_work/vet/subaru_astrometry.csv" --out "$subaru_work/link"
python code/season.py --kernel "$subaru_work/de440s.bsp" --cache "$subaru_work/horizons" \
  --orbit "$subaru_work/link/linked_orbit.json" --out "$subaru_work/ephemeris_2021.csv"
python code/fetch.py --tiles results/linked_tiles.csv --out "$subaru_work/linked-warps" --dates 2019-10-02
python code/epoch_search.py --warps "$subaru_work/linked-warps" --tile linked2019 \
  --ephemeris "$subaru_work/link/linked_ephemeris.csv" --night 2019-10-02 --out "$subaru_work/2019-search"

python code/fetch.py --tiles results/known_tiles.csv --out "$subaru_work/known-control" \
  --tile-prefix known17 --dates 2019-10-02 2020-10-17
python code/epoch_search.py --warps "$subaru_work/known-control" --tile known17 \
  --ephemeris results/known_se106_ephemeris.csv --night 2020-10-17 --major 2 --minor 2 \
  --out "$subaru_work/positive-control"
```

[2019_tiles.csv](results/2019_tiles.csv) 另列初始剖面的档案探查位置。它们用于覆盖记录，2019 的科学搜索使用获得三夜关联后的窄窗口。原下载摘要及其他历元的校验和在 [archive/downloads.json](results/archive/downloads.json) 和 [archive/other_visits.csv](results/archive/other_visits.csv)。
