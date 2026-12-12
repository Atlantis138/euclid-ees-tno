"""Euclid-agnostic moving-object search over the 2020 Subaru corridor (see ../PROTOCOL.md).

Steps:
  tiles  : process each tile of config/tiles.csv (fetch -> search real/scramble/inject -> delete pixels); resumable
  link   : link per-night tracklets across nights, write the frozen mover catalogue and control summaries
This module never reads Euclid data, the orbit, or P1-574 positions.
"""
import argparse
import csv
import hashlib
import io
import json
import tarfile
import time
import warnings
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter, maximum_filter

warnings.filterwarnings("ignore", category=FITSFixedWarning)
warnings.filterwarnings("ignore", message="All-NaN slice encountered")

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
OUT = Path(__import__("os").environ.get("BLIND_OUT", STUDY / "results"))
PX = 0.168
BAD = ("BAD", "SAT", "INTRP", "CR", "EDGE", "SUSPECT", "NO_DATA", "BRIGHT_OBJECT", "CROSSTALK", "UNMASKEDNAN")
SEL = CFG["selection"]
FW = SEL["target_fwhm_arcsec"]
SIG_PX = FW / 2.35482 / PX


# ---------------------------------------------------------------- fetch
def fetch_tile(row, d):
    d.mkdir(parents=True, exist_ok=True)
    done = d / "download.json"
    if done.exists():
        return json.loads(done.read_text())
    h = CFG["hscla"]
    q = dict(ra=f'{row["ra_deg"]}deg', dec=f'{row["dec_deg"]}deg', sw=f'{row["halfwidth_arcsec"]}arcsec',
             sh=f'{row["halfheight_arcsec"]}arcsec', type="warp", filter=h["filter"], rerun=h["rerun"],
             image="true", mask="true", variance=str(h["variance"]).lower(), nodata="true")
    last = None
    for attempt in range(h["retries"] + 1):
        try:
            t0 = time.time()
            kept, seen, nbytes = [], 0, 0
            with requests.get(h["url"], params=q, timeout=(30, 600), stream=True) as r:
                ctype = r.headers.get("Content-Type", "")
                if r.status_code != 200 or "tar" not in ctype:
                    raise RuntimeError(f"HTTP {r.status_code} {ctype}")
                r.raw.decode_content = True
                with tarfile.open(fileobj=r.raw, mode="r|*") as tar:
                    for m in tar:
                        name = Path(m.name).name
                        if not (m.isfile() and name.startswith("warp-") and name.endswith(".fits")):
                            continue
                        blob = tar.extractfile(m).read()
                        seen += 1
                        hd = fits.getheader(io.BytesIO(blob))
                        t = Time(hd["DATE-AVG"], scale=hd["TIMESYS"].lower())
                        utc = t.utc.isot
                        if not any(utc.startswith(x) for x in h["keep_dates"]):
                            continue
                        if hd["FILTER"].strip() != SEL["filter"] or float(hd["EXPTIME"]) != SEL["exposure_s"]:
                            continue
                        visit = int(name[5:-5])
                        (d / name).write_bytes(blob)
                        nbytes += len(blob)
                        kept.append(dict(visit=visit, utc=utc, tai=t.tai.isot, zp_ab=2.5 * np.log10(hd["FLUXMAG0"]),
                                         sha256=hashlib.sha256(blob).hexdigest(), bytes=len(blob)))
            rec = dict(tile=row["tile"], query=q, status="ok", warps_received=seen, kept=sorted(kept, key=lambda k: k["utc"]),
                       kept_bytes=nbytes, seconds=time.time() - t0, retrieved_utc=Time.now().isot, attempts=attempt + 1)
            done.write_text(json.dumps(rec) + "\n")
            return rec
        except (requests.RequestException, OSError, RuntimeError, tarfile.TarError) as exc:
            last = f"{type(exc).__name__}: {exc}"[:300]
            for f in d.glob("warp-*.fits"):
                f.unlink()
            time.sleep(15 * 2 ** attempt)
    return dict(tile=row["tile"], query=q, status="failed", error=last, attempts=h["retries"] + 1)


# ---------------------------------------------------------------- images
def robust_sigma(a):
    a = a[np.isfinite(a)]
    return float(1.4826 * np.median(np.abs(a - np.median(a)))) if a.size else np.nan


def read(path):
    with fits.open(path) as hd:
        ext = {h.header.get("EXTTYPE"): h for h in hd[1:]}
        img, msk = ext["IMAGE"], ext["MASK"]
        data = np.array(img.data, dtype=np.float32)
        flag = sum(1 << msk.header[f"MP_{n}"] for n in BAD if f"MP_{n}" in msk.header)
        good = ((msk.data & flag) == 0) & np.isfinite(data)
        return data, good, WCS(img.header).celestial


def archived_seeing():
    out = {}
    with (REPO / "archive/euclid-ees/subaru/results/visits.csv").open() as f:
        for r in csv.DictReader(f):
            if r["seeing_estimated"] == "True" and r["seeing_fwhm_arcsec"]:
                out[int(r["visit"])] = float(r["seeing_fwhm_arcsec"])
    return out


def sep_seeing(data, good):
    import sep
    noise = robust_sigma(data[good])
    if not np.isfinite(noise) or noise <= 0:
        return None
    obj = sep.extract(np.where(good, data - np.median(data[good]), 0.).astype(np.float32), 8, err=noise, minarea=10, mask=~good)
    size = 2.35482 * np.sqrt(obj["a"] * obj["b"]) * PX
    ok = (size > .35) & (size < 1.9) & (obj["b"] > .8 * obj["a"]) & (obj["peak"] > 25 * noise) & (obj["flag"] == 0)
    return float(np.percentile(size[ok], 35)) if ok.sum() >= 3 else None


def load_tile(d, rec, seeing_arch, typical):
    """Normalised, PSF-matched visits (before any injection), with metadata."""
    visits = []
    wc0 = None
    for k in rec["kept"]:
        data, good, wc = read(d / f"warp-{k['visit']}.fits")
        if good.sum() < 1000:
            continue
        if wc0 is None:
            wc0 = wc
        else:
            np.testing.assert_allclose(wc.pixel_to_world_values(20., 20.), wc0.pixel_to_world_values(20., 20.), rtol=0, atol=2e-8)
        fwhm = seeing_arch.get(k["visit"]) or sep_seeing(data, good) or typical
        if fwhm > SEL["max_seeing_arcsec"]:
            continue
        data = (data - np.median(data[good])) * 10 ** ((27 - k["zp_ab"]) / 2.5)
        visits.append(dict(visit=k["visit"], utc=k["utc"], tai=k["tai"], fwhm=fwhm, raw=data, good=good))
    return visits, wc0


def psf_match(v, inject=None):
    d = v["raw"].copy()
    if inject is not None:
        d += inject
    s = np.sqrt(max(FW ** 2 - v["fwhm"] ** 2, 0)) / 2.35482 / PX
    good = v["good"]
    if s > .15:
        d = gaussian_filter(np.where(good, d, 0.), s)
        good = gaussian_filter(good.astype(np.float32), s) > .995
    return np.where(good, d, np.nan).astype(np.float32)


def gaussian_stamp(shape, x0, y0, flux, fwhm):
    s = fwhm / 2.35482 / PX
    y, x = np.mgrid[:shape[0], :shape[1]]
    return (flux / (2 * np.pi * s * s) * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * s * s))).astype(np.float32)


# ---------------------------------------------------------------- search
def velocity_grid():
    g = CFG["velocity_grid_arcsec_per_h"]
    ve = np.arange(g["east"][0], g["east"][1] + 1e-9, g["step"])
    vn = np.arange(g["north"][0], g["north"][1] + 1e-9, g["step"])
    return np.array([(a, b) for a in ve for b in vn])


def en_to_pix(wc):
    """2x2 matrix mapping (dE, dN) arcsec to (dx, dy) pixels at the tile centre."""
    ny, nx = wc.pixel_shape[::-1] if wc.pixel_shape else (100, 100)
    x0, y0 = nx / 2, ny / 2
    ra, dec = wc.pixel_to_world_values(x0, y0)
    cosd = np.cos(np.deg2rad(dec))
    pe = np.array(wc.world_to_pixel_values(ra + 1 / 3600 / cosd, dec)) - [x0, y0]
    pn = np.array(wc.world_to_pixel_values(ra, dec + 1 / 3600)) - [x0, y0]
    return np.c_[pe, pn]  # columns: per arcsec E, per arcsec N


def search_night(cube, hours, sigmas, M, vgrid, min_visits):
    """Shift-and-stack; return max S/N map, argmax velocity index, flux map."""
    n, ny, nx = cube.shape
    w = 1 / np.square(sigmas)
    f = np.nan_to_num(cube) * w[:, None, None]
    valid = np.isfinite(cube).astype(np.float32) * w[:, None, None]
    cnt = np.isfinite(cube).astype(np.int16)
    best = np.full((ny, nx), -np.inf, np.float32)
    arg = np.zeros((ny, nx), np.int32)
    bflux = np.zeros((ny, nx), np.float32)
    pad = int(np.ceil(np.abs(vgrid).max() * np.abs(hours).max() * np.abs(M).sum(1).max())) + 2
    F = np.pad(f, ((0, 0), (pad, pad), (pad, pad)))
    V = np.pad(valid, ((0, 0), (pad, pad), (pad, pad)))
    C = np.pad(cnt, ((0, 0), (pad, pad), (pad, pad)))
    for iv, v in enumerate(vgrid):
        dpix = np.rint((M @ (v[:, None] * hours[None, :])).T).astype(int)  # (n, 2): dx, dy
        num = np.zeros((ny, nx), np.float32)
        den = np.zeros((ny, nx), np.float32)
        c = np.zeros((ny, nx), np.int16)
        for i, (dx, dy) in enumerate(dpix):
            sl = (slice(pad + dy, pad + dy + ny), slice(pad + dx, pad + dx + nx))
            num += F[i][sl]
            den += V[i][sl]
            c += C[i][sl]
        with np.errstate(invalid="ignore", divide="ignore"):
            sn = np.where(c >= min_visits, num / np.sqrt(den), -np.inf).astype(np.float32)
        upd = sn > best
        best[upd] = sn[upd]
        arg[upd] = iv
        with np.errstate(invalid="ignore", divide="ignore"):
            bflux[upd] = (num / den)[upd]
    return best, arg, bflux


def peaks(best, arg, bflux, vgrid, wc, t_ref, snr_min, nms_arcsec):
    r = max(1, int(round(nms_arcsec / PX)))
    fin = np.where(np.isfinite(best), best, -np.inf)
    loc = (fin == maximum_filter(fin, size=2 * r + 1)) & (fin >= snr_min)
    ys, xs = np.nonzero(loc)
    out = []
    for y, x in zip(ys, xs):
        ra, dec = wc.pixel_to_world_values(float(x), float(y))
        mag = float(27 - 2.5 * np.log10(bflux[y, x])) if bflux[y, x] > 0 else None
        out.append(dict(x=int(x), y=int(y), ra=float(ra), dec=float(dec), t_ref_utc=t_ref, snr=float(best[y, x]),
                        vE=float(vgrid[arg[y, x], 0]), vN=float(vgrid[arg[y, x], 1]), mag=mag))
    return out


def run_pass(visits, wc, vgrid, M, mode, rng=None, fakes=None):
    """mode: real | scramble | inject. Returns per-night tracklets."""
    tr = CFG["tracklet"]
    imgs = []
    for v in visits:
        inj = None
        if fakes:
            t = Time(v["utc"]).jd
            inj = np.zeros_like(v["raw"])
            for fk in fakes:
                dt_h = (t - fk["t_ref_jd"]) * 24
                dx, dy = M @ (np.array([fk["vE"], fk["vN"]]) * dt_h)
                inj += gaussian_stamp(inj.shape, fk["x"] + dx, fk["y"] + dy, 10 ** ((27 - fk["mag"]) / 2.5), v["fwhm"])
        imgs.append(psf_match(v, inj))
    cube = np.array(imgs)
    day = np.array([v["utc"][:10] for v in visits])
    jd = np.array([Time(v["utc"]).jd for v in visits])
    res = {}
    for night in CFG["search_nights"]:
        ix = np.flatnonzero(day == night)
        other = cube[day != night]
        if len(ix) < SEL["min_visits_per_night"] or len(other) < SEL["min_template_visits"]:
            res[night] = dict(status="insufficient visits", n_visits=int(len(ix)), n_template=int(len(other)))
            continue
        tmpl = np.nanmedian(other, axis=0)
        tmpl[np.isfinite(other).sum(0) < SEL["min_template_visits"]] = np.nan
        diff = cube[ix] - tmpl[None]
        filt = np.array([gaussian_filter(np.nan_to_num(dd), SIG_PX) * 4 * np.pi * SIG_PX ** 2 for dd in diff])
        filt[~np.isfinite(diff)] = np.nan
        sig = np.array([robust_sigma(ff) for ff in filt])
        t_ref = jd[ix].mean()
        hours = (jd[ix] - t_ref) * 24
        if mode == "scramble":
            hours = rng.permutation(hours)
        best, arg, bflux = search_night(filt, hours, sig, M, vgrid, tr["min_visits"])
        cover = None
        if fakes:
            cover = []
            ny, nx = cube.shape[1:]
            for fk in fakes:
                n_ok = 0
                for i in ix:
                    dx, dy = M @ (np.array([fk["vE"], fk["vN"]]) * (jd[i] - fk["t_ref_jd"]) * 24)
                    x, y = int(round(fk["x"] + dx)), int(round(fk["y"] + dy))
                    n_ok += bool(0 <= x < nx and 0 <= y < ny and np.isfinite(diff[list(ix).index(i), y, x]))
                cover.append(n_ok)
        res[night] = dict(status="ok", n_visits=int(len(ix)), visits=[visits[i]["visit"] for i in ix],
                          span_h=float((jd[ix].max() - jd[ix].min()) * 24), fake_valid_visits=cover,
                          t_ref_jd=float(t_ref), sigma_flux=sig.tolist(),
                          tracklets=peaks(best, arg, bflux, vgrid, wc, Time(t_ref, format="jd").utc.isot,
                                          tr["snr_min"], tr["nms_radius_arcsec"]))
    return res


def make_fakes(visits, wc, rng, vgrid):
    c = CFG["controls"]
    ny, nx = visits[0]["raw"].shape
    t_ref = Time(CFG["reference_utc"], scale="utc").jd
    out = []
    for k in range(c["injections_per_tile"]):
        v = vgrid[rng.integers(len(vgrid))]
        out.append(dict(x=float(rng.uniform(.2, .8) * nx), y=float(rng.uniform(.2, .8) * ny), vE=float(v[0]), vN=float(v[1]),
                        mag=float(c["injection_mags"][k % len(c["injection_mags"])]), t_ref_jd=t_ref))
    for f in out:
        f["ra"], f["dec"] = map(float, wc.pixel_to_world_values(f["x"], f["y"]))
    return out


def tile_rows(a):
    rows = list(csv.DictReader((STUDY / "config/tiles.csv").open()))
    return [r for r in rows if r["tile"] in a.only] if a.only else rows


def cmd_fetch(a):
    """Sequential download (concurrency 1) of all tiles; resumable."""
    for row in tile_rows(a):
        t0 = time.time()
        rec = fetch_tile(row, a.work / row["tile"])
        if rec["status"] != "ok":
            (a.work / row["tile"]).mkdir(parents=True, exist_ok=True)
            (a.work / row["tile"] / "failed.json").write_text(json.dumps(rec) + "\n")
        print(row["tile"], "fetch", rec["status"], len(rec.get("kept", [])), rec.get("kept_bytes"), f"{time.time()-t0:.0f}s", flush=True)


def cmd_tiles(a):
    from multiprocessing import Pool
    rows = [r for r in tile_rows(a) if not (OUT / "tiles" / f"{r['tile']}.json").exists()]
    (OUT / "tiles").mkdir(parents=True, exist_ok=True)
    with Pool(a.jobs) as pool:
        for msg in pool.imap_unordered(process_tile, [(r, a.work, a.keep) for r in rows]):
            print(msg, flush=True)


def process_tile(args):
    row, work, keep = args
    seeing_arch = archived_seeing()
    typical = float(np.median(list(seeing_arch.values())))
    vgrid = velocity_grid()
    tdir = OUT / "tiles"
    if True:
        outp = tdir / f"{row['tile']}.json"
        t0 = time.time()
        d = work / row["tile"]
        if (d / "download.json").exists():
            rec = json.loads((d / "download.json").read_text())
        elif (d / "failed.json").exists():
            rec = json.loads((d / "failed.json").read_text())
        else:
            return f"{row['tile']} not fetched"
        result = dict(tile=row["tile"], download={k: v for k, v in rec.items()})
        if rec["status"] == "ok":
            visits, wc = load_tile(d, rec, seeing_arch, typical)
            result["n_visits_used"] = len(visits)
            if visits:
                M = en_to_pix(wc)
                result["en_to_pix"] = M.tolist()
                ny, nx = visits[0]["raw"].shape
                result["shape"] = [ny, nx]
                corners = [wc.pixel_to_world_values(x, y) for x, y in ((0, 0), (nx - 1, 0), (nx - 1, ny - 1), (0, ny - 1))]
                result["corners_radec"] = [list(map(float, c)) for c in corners]
                result["real"] = run_pass(visits, wc, vgrid, M, "real")
                result["scramble"] = run_pass(visits, wc, vgrid, M, "scramble",
                                              rng=np.random.default_rng([CFG["controls"]["scramble_seed"], int(row["tile"][1:3])]))
                rng = np.random.default_rng([CFG["controls"]["injection_seed"], int(row["tile"][1:3]), row["tile"][-1] == "n"])
                fakes = make_fakes(visits, wc, rng, vgrid)
                result["fakes"] = fakes
                result["inject"] = run_pass(visits, wc, vgrid, M, "inject", fakes=fakes)
        result["seconds"] = time.time() - t0
        outp.write_text(json.dumps(result) + "\n")
        if not keep:
            for f in d.glob("warp-*.fits"):
                f.unlink()
        n = {m: sum(len(v.get("tracklets", [])) for v in result.get(m, {}).values()) for m in ("real", "scramble", "inject")}
        return f"{row['tile']} done {n} {result['seconds']:.0f}s"


# ---------------------------------------------------------------- linking
def link_mode(tiles, mode):
    L = CFG["link"]
    nights = CFG["search_nights"]
    allt = {n: [] for n in nights}
    spans = {n: float(np.median([T[mode][n]["span_h"] for T in tiles if T.get(mode, {}).get(n, {}).get("status") == "ok"] or [1.]))
             for n in nights}
    for T in tiles:
        for n in nights:
            r = T.get(mode, {}).get(n, {})
            for t in r.get("tracklets", []):
                allt[n].append(dict(t, tile=T["tile"], night=n, t_jd=r["t_ref_jd"]))
    # de-duplicate overlapping tiles: same night, within 1 arcsec and |dv| < 0.3 -> keep the higher S/N
    for n in nights:
        ts = sorted(allt[n], key=lambda t: -t["snr"])
        keep = []
        for t in ts:
            if any(abs(t["ra"] - k["ra"]) * 3600 * np.cos(np.deg2rad(t["dec"])) < 1 and abs(t["dec"] - k["dec"]) * 3600 < 1
                   and np.hypot(t["vE"] - k["vE"], t["vN"] - k["vN"]) < .3 for k in keep):
                continue
            keep.append(t)
        allt[n] = keep

    def tol(t):
        return max(L["min_vel_tol_arcsec_per_h"], L["fwhm_over_span"] / max(spans[t["night"]], 1e-3))

    def vpos(a, b):
        dt = (b["t_jd"] - a["t_jd"]) * 24
        cosd = np.cos(np.deg2rad(a["dec"]))
        return np.array([(b["ra"] - a["ra"]) * 3600 * cosd, (b["dec"] - a["dec"]) * 3600]) / dt

    def ok(a, b):
        v = vpos(a, b)
        return (np.hypot(*(v - [a["vE"], a["vN"]])) <= tol(a) and np.hypot(*(v - [b["vE"], b["vN"]])) <= tol(b)
                and np.hypot(*v) >= L["min_speed_arcsec_per_h"])

    def middle_ok(a, b, c):
        v = vpos(a, c)
        dt = (b["t_jd"] - a["t_jd"]) * 24
        cosd = np.cos(np.deg2rad(a["dec"]))
        d = np.array([(b["ra"] - a["ra"]) * 3600 * cosd, (b["dec"] - a["dec"]) * 3600]) - v * dt
        return np.hypot(*d) <= L["middle_night_tol_arcsec"]

    links = []
    n0, n1, n2 = nights
    for a in allt[n0]:
        for b in allt[n1]:
            if ok(a, b):
                for c in allt[n2]:
                    if ok(b, c) and ok(a, c) and middle_ok(a, b, c):
                        links.append([a, b, c])
    used = {id(t) for l in links for t in l}
    for x, y in ((n0, n1), (n1, n2), (n0, n2)):
        for a in allt[x]:
            for b in allt[y]:
                if ok(a, b) and not (id(a) in used and id(b) in used and any(a in l and b in l for l in links)):
                    links.append([a, b])
    out = []
    for l in links:
        snr = np.array([t["snr"] for t in l])
        if snr.min() < CFG["tracklet"]["snr_min"] or np.sqrt((snr ** 2).sum()) < L["joint_snr_min"]:
            continue
        out.append(dict(nights=[t["night"] for t in l], joint_snr=float(np.sqrt((snr ** 2).sum())), tracklets=l))
    # drop pairs fully contained in a triple
    trip = [set(map(id, o["tracklets"])) for o in out if len(o["tracklets"]) == 3]
    out = [o for o in out if len(o["tracklets"]) == 3 or not any(set(map(id, o["tracklets"])) <= s for s in trip)]
    out.sort(key=lambda o: -o["joint_snr"])
    return out, dict({n: len(v) for n, v in allt.items()}, spans_h=spans)


def ref_position(link):
    """Linear extrapolation of the highest-S/N tracklet to the reference epoch."""
    t = max(link["tracklets"], key=lambda t: t["snr"])
    dt = (Time(CFG["reference_utc"], scale="utc").jd - t["t_jd"]) * 24
    cosd = np.cos(np.deg2rad(t["dec"]))
    return t["ra"] + t["vE"] * dt / 3600 / cosd, t["dec"] + t["vN"] * dt / 3600


def in_region(ra, dec):
    c = json.loads((STUDY / "config/corridor.json").read_text())
    ra0, dec0 = c["center_radec_deg"]
    e = (ra - ra0) * np.cos(np.deg2rad(dec0)) * 3600
    n = (dec - dec0) * 3600
    u, w = np.array(c["along_unit_en"]), np.array(c["cross_unit_en"])
    s, cc = e * u[0] + n * u[1], e * w[0] + n * w[1]
    line = np.array(c["centerline_s_c_arcsec"])
    lo, hi = c["along_range_arcsec"]
    ext = CFG["footprint"]["end_extension_arcsec"]
    if not (lo - ext <= s <= hi + ext):
        return False
    return abs(cc - np.interp(s, line[:, 0], line[:, 1])) <= 125


def cmd_link(a):
    tiles = [json.loads(p.read_text()) for p in sorted((OUT / "tiles").glob("*.json"))]
    summary = dict(tiles_total=len(list(csv.DictReader((STUDY / "config/tiles.csv").open()))), tiles_processed=len(tiles),
                   tiles_failed=[T["tile"] for T in tiles if T["download"]["status"] != "ok"],
                   nights_status={T["tile"]: {n: T.get("real", {}).get(n, {}).get("status") for n in CFG["search_nights"]}
                                  for T in tiles})
    for mode in ("real", "scramble", "inject"):
        links, counts = link_mode(tiles, mode)
        for l in links:
            ra, dec = ref_position(l)
            l["ref_radec"] = [ra, dec]
            l["in_catalogue_region"] = bool(in_region(ra, dec))
        summary[mode] = dict(tracklets_per_night=counts, n_links=len(links),
                             n_links_in_region=sum(l["in_catalogue_region"] for l in links),
                             n_three_night=sum(len(l["nights"]) == 3 for l in links))
        (OUT / f"links_{mode}.json").write_text(json.dumps(links, indent=0) + "\n")
    # injection recovery: a fake is recovered if a link has, on >= 2 nights, a tracklet within 1.5" and 0.4"/h of it
    rec = []
    inj_links = json.loads((OUT / "links_inject.json").read_text())
    R = CFG["controls"]["recovery_radius_arcsec"]
    for T in tiles:
        for k, f in enumerate(T.get("fakes", [])):
            good_nights = [n for n in CFG["search_nights"]
                           if T["inject"].get(n, {}).get("status") == "ok" and (T["inject"][n]["fake_valid_visits"] or [0] * 9)[k] >= 3]
            best = 0
            for l in inj_links:
                hit = set()
                for t in l["tracklets"]:
                    dt = (t["t_jd"] - f["t_ref_jd"]) * 24
                    cosd = np.cos(np.deg2rad(f["dec"]))
                    pe = (t["ra"] - f["ra"]) * 3600 * cosd - f["vE"] * dt
                    pn = (t["dec"] - f["dec"]) * 3600 - f["vN"] * dt
                    if np.hypot(pe, pn) <= R:
                        hit.add(t["night"])
                best = max(best, len(hit))
            rec.append(dict(tile=T["tile"], mag=f["mag"], vE=f["vE"], vN=f["vN"], speed=float(np.hypot(f["vE"], f["vN"])),
                            good_nights=good_nights, eligible=len(good_nights) >= 2, recovered=best >= 2, nights_in_best_link=best))
    eligible = [r for r in rec if r["eligible"] and r["speed"] >= CFG["link"]["min_speed_arcsec_per_h"]]
    summary["injection"] = {str(m): dict(n_injected=sum(r["mag"] == m for r in rec), n_eligible=sum(r["mag"] == m for r in eligible),
                                         recovered=sum(r["recovered"] for r in eligible if r["mag"] == m))
                            for m in CFG["controls"]["injection_mags"]}
    (OUT / "injections.json").write_text(json.dumps(rec, indent=0) + "\n")
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "nights_status"}, indent=1))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["fetch", "tiles", "link"])
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/blind2020"))
    p.add_argument("--only", nargs="*")
    p.add_argument("--keep", action="store_true", help="keep pixels after processing")
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
