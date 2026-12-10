"""Difference-image matched-filter search on a Subaru orbit corridor."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, map_coordinates
import sep

NIGHTS = ("2020-10-15", "2020-10-16", "2020-10-17")
BAD_PLANES = ("BAD", "SAT", "INTRP", "CR", "EDGE", "SUSPECT", "NO_DATA", "BRIGHT_OBJECT",
              "CROSSTALK", "UNMASKEDNAN")
PX = 0.168
TARGET_FWHM = 1.20
SIGMA = TARGET_FWHM/2.35482/PX
REF_UTC = "2020-10-16T11:00:00.000"
warnings.filterwarnings("ignore", category=FITSFixedWarning)
warnings.filterwarnings("ignore", message="All-NaN slice encountered")


def robust_sigma(arr):
    return float(1.4826*np.nanmedian(np.abs(arr-np.nanmedian(arr))))


def read_images(path):
    with fits.open(path) as hdus:
        extensions = {h.header.get("EXTTYPE"): h for h in hdus[1:]}
        image = extensions["IMAGE"]
        masks = extensions["MASK"]
        data = np.array(image.data, dtype=np.float32)
        mh = masks.header
        flag = sum(1 << mh[f"MP_{name}"] for name in BAD_PLANES if f"MP_{name}" in mh)
        good = ((masks.data & flag) == 0) & np.isfinite(data)
        return data, good, WCS(image.header).celestial


def determine_seeing(data, good):
    noise = robust_sigma(data[good])
    med = np.median(data[good])
    if not np.isfinite(noise) or noise <= 0:
        return np.array([])
    objects = sep.extract(np.where(good, data-med, 0.).astype(np.float32), 8,
                          err=noise, minarea=10, mask=~good)
    size = 2.35482*np.sqrt(objects["a"]*objects["b"])*PX
    ok = ((size > .35) & (size < 1.9) & (objects["b"] > .8*objects["a"])
          & (objects["peak"] > 25*noise) & (objects["flag"] == 0))
    return size[ok]


def metadata(root):
    return {d.name: {int(r["visit"]): r for p in sorted(d.glob("warp-*.json"))
                     if p.with_suffix(".fits").exists()
                     for r in [json.loads(p.read_text())] if r["filter"] == "r2"
                     and p.with_suffix(".fits").stat().st_size == r["bytes"]}
            for d in sorted(root.iterdir()) if d.is_dir()}


def preprocess(root, tiles, capture=None, inject=None):
    # Use the robust lower half of high-S/N round sources across available tiles;
    # galaxies and low S/N sources broaden the distribution.
    seeing = defaultdict(list)
    for tile, rows in tiles.items():
        for visit in rows:
            path = root/tile/f"warp-{visit}.fits"
            d, good, _ = read_images(path)
            if good.sum() >= 1000:
                seeing[visit].extend(determine_seeing(d, good))
    adopted = {v: float(np.percentile(s, 35)) for v, s in seeing.items() if len(s) >= 3}
    typical = float(np.median(list(adopted.values()))) if adopted else 0.85
    maps = defaultdict(dict)
    for tile, rows in tiles.items():
        cube, entries = [], []
        for visit, row in rows.items():
            width = adopted.get(visit, typical)
            row.update(seeing_fwhm_arcsec=width, seeing_sources=len(seeing[visit]),
                       seeing_estimated=visit in adopted)
            if width > TARGET_FWHM:
                row["processing"] = "seeing above target"
                continue
            d, good, wc = read_images(root/tile/f"warp-{visit}.fits")
            if good.sum() < 1000:
                row["processing"] = "insufficient valid pixels"
                continue
            if entries:
                # All visits of a cutout must land on the same sky pixel grid.
                np.testing.assert_allclose(wc.pixel_to_world_values(20., 20.),
                                           entries[0][2].pixel_to_world_values(20., 20.),
                                           rtol=0, atol=2e-8)
            d = (d-np.median(d[good]))*10**((27-row["zp_ab"])/2.5)
            if inject is not None:
                inject(d, wc, row, width)
            s = np.sqrt(TARGET_FWHM**2-width**2)/2.35482/PX
            if s > .15:
                d = gaussian_filter(np.where(good, d, 0.), s)
                good = gaussian_filter(good.astype(np.float32), s) > .995
            cube.append(np.where(good, d, np.nan))
            entries.append((visit, row, wc))
        if not entries:
            continue
        cube = np.array(cube, dtype=np.float32)
        day = np.array([r["utc"][:10] for _, r, _ in entries])
        for night in NIGHTS:
            if not (day == night).any():
                continue
            other = cube[day != night]
            if len(other) < 4:
                continue
            template = np.nanmedian(other, axis=0)
            template[np.isfinite(other).sum(0) < 4] = np.nan
            for k in np.flatnonzero(day == night):
                visit, row, wc = entries[k]
                if row["exposure_s"] != 150:
                    row["processing"] = "exposure length outside primary selection"
                    continue
                image = cube[k] - template
                good = np.isfinite(image)
                filtered = 4*np.pi*SIGMA**2*gaussian_filter(np.where(good, image, 0.), SIGMA)
                good = (gaussian_filter(good.astype(np.float32), SIGMA) > .995)
                good[:12] = good[-12:] = False
                good[:, :12] = good[:, -12:] = False
                filtered[~good] = np.nan
                if good.sum() < 1000:
                    row["processing"] = "insufficient valid difference pixels"
                    continue
                noise = robust_sigma(filtered)
                if noise <= 0 or not np.isfinite(noise):
                    row["processing"] = "invalid matched-filter noise"
                    continue
                row.update(processing="searchable", matched_flux_sigma_ab27=noise,
                           usable_pixel_fraction=float(good.mean()),
                           single_frame_5sigma_mag_ab=27-2.5*np.log10(5*noise))
                maps[visit][tile] = (filtered, wc, row)
                if capture is not None:
                    capture(visit, tile, row, wc, cube[k], template, image)
    return dict(maps)


class Corridor:
    def __init__(self, orbit, step):
        self.reference = orbit["grid_dates_utc"].index(REF_UTC)
        self.jd = Time(orbit["grid_dates_utc"]).utc.mjd
        tracks = np.asarray(orbit["profile_radec_deg"])
        self.ref = tracks[orbit["nominal_index"], self.reference]
        self.cos = np.cos(np.deg2rad(self.ref[1]))
        xy = self.to_xy(tracks)
        self.profiles = xy[:, self.reference]
        order = np.argsort(self.profiles[:, 0])
        self.profiles = self.profiles[order]
        self.track = CubicSpline(self.jd[1:-1], xy[order, 1:-1], axis=1)
        self.rv = np.asarray(orbit["rv_au_day"])[order]
        x = np.arange(self.profiles[0, 0]-120, self.profiles[-1, 0]+120, step)
        y = np.arange(-125, 125+step/2, step)
        self.offsets = np.stack(np.meshgrid(x, y), axis=-1).reshape(-1, 2)
        self.points = self.offsets.copy()
        self.points[:, 1] += np.interp(self.points[:, 0], *self.profiles.T)
        self.shape = (len(y), len(x))

    def to_xy(self, radec):
        return (radec-self.ref)*[self.cos*3600, 3600]

    def to_sky(self, xy):
        return xy/[self.cos*3600, 3600]+self.ref

    def motion(self, points, mjd, control_deg=0):
        t = (mjd-self.jd[self.reference])
        # 14 Oct supplies template only. All searched visits lie within tabulated knots.
        center = self.jd[self.reference]
        if not self.jd[1] <= mjd <= self.jd[-2]:
            raise ValueError("Visit outside 2020 ephemeris grid")
        dx, dy = (self.track(center+t)-self.track(center)).T
        if control_deg:
            theta = np.deg2rad(control_deg)
            dx, dy = np.cos(theta)*dx-np.sin(theta)*dy, np.sin(theta)*dx+np.cos(theta)*dy
        return points+np.stack([np.interp(points[:, 0], self.profiles[:, 0], d)
                                for d in (dx,dy)], axis=1)


def sample(images, corridor, sky, points):
    """Deduplicate visits by preferring the tile with greatest edge clearance."""
    flux = np.zeros(len(points), dtype=np.float32)
    weight = np.zeros_like(flux)
    clearance = np.zeros_like(flux)
    for _, (im, wc, row) in images.items():
        ny, nx = im.shape
        center = np.array(wc.pixel_to_world_values(nx/2, ny/2))
        cc = corridor.to_xy(center)
        near = np.flatnonzero((abs(points[:,0]-cc[0]) < nx*PX*.55) &
                              (abs(points[:,1]-cc[1]) < ny*PX*.55))
        if not len(near):
            continue
        x, y = wc.world_to_pixel_values(*sky[near].T)
        edge = np.minimum.reduce([x, nx-1-x, y, ny-1-y])
        ok = edge > clearance[near]
        near, x, y, edge = near[ok], x[ok], y[ok], edge[ok]
        f = map_coordinates(im, [y, x], order=1, cval=np.nan, prefilter=False)
        keep = np.isfinite(f)
        ix = near[keep]
        flux[ix] = f[keep]
        weight[ix] = 1/row["matched_flux_sigma_ab27"]**2
        clearance[ix] = edge[keep]
    return flux, weight


def scan(maps, c, points, control_deg=0):
    sums = np.zeros((3,len(points)), dtype=np.float32)
    weights = np.zeros_like(sums)
    counts = np.zeros_like(sums, dtype=np.uint16)
    positive = np.zeros_like(counts)
    halves = np.zeros((2,len(points)), dtype=np.float32)
    halfw = np.zeros_like(halves)
    seen_night = defaultdict(int)
    for visit, images in sorted(maps.items()):
        row = next(iter(images.values()))[2]
        k = NIGHTS.index(row["utc"][:10])
        p = c.motion(points, row["mjd_utc"], control_deg)
        flux, weight = sample(images, c, c.to_sky(p), p)
        sums[k] += weight*flux
        weights[k] += weight
        counts[k] += weight > 0
        positive[k] += (weight > 0) & (flux > 0)
        i = (seen_night[k]//2) % 2
        seen_night[k] += 1
        halves[i] += weight*flux
        halfw[i] += weight
    return sums, weights, counts, positive, halves, halfw


def zscore(num, den):
    return np.divide(num, np.sqrt(den), out=np.zeros_like(num), where=den>0)


def candidates(c, points, stats, scales, joint_scale, limit=30):
    s, w, n, pos, h, hw = stats
    per = zscore(s,w)/scales[:,None]
    joint = zscore(s.sum(0),w.sum(0))/joint_scale
    valid = (n >= 3).sum(0) >= 2
    idx = np.flatnonzero(valid)
    idx = idx[np.argsort(joint[idx])[::-1]]
    peaks = []
    for j in idx:
        if any(np.linalg.norm(points[j]-points[p["index"]]) < 3 for p in peaks):
            continue
        force = float(s[:,j].sum()/w[:,j].sum())
        peak = dict(index=int(j), ra_deg=float(c.to_sky(points[j])[0]),
                    dec_deg=float(c.to_sky(points[j])[1]), snr=float(joint[j]),
                    snr_nominal=float(zscore(s.sum(0)[j:j+1],w.sum(0)[j:j+1])[0]),
                    night_snr=per[:,j].tolist(), visits=n[:,j].tolist(),
                    positive_visits=pos[:,j].tolist(), halves_snr=zscore(h[:,j],hw[:,j]).tolist(),
                    mag_ab=float(27-2.5*np.log10(force)) if force>0 else None,
                    gate=bool(joint[j]>=7 and ((per[:,j]>=4)&(n[:,j]>=3)).sum()>=2))
        peaks.append(peak)
        if len(peaks) >= limit:
            break
    passing = valid&(joint >= 7)&(((per >= 4)&(n>=3)).sum(0)>=2)
    return peaks, joint, valid, passing


def coherence_summary(stats, scales, joint_scale):
    """Exploratory diagnostics applied symmetrically to the science and rotated scans."""
    s,w,n,pos,h,hw=stats
    z=zscore(s,w)/scales[:,None]
    joint=zscore(s.sum(0),w.sum(0))/joint_scale
    flux=np.divide(s,w,out=np.zeros_like(s),where=w>0)
    all3=(n>=3).all(0)
    three_gate=all3&(z>=4).all(0)&(joint>=7)
    flux_min=10**((27-25.36)/2.5)
    flux_max=10**((27-23.36)/2.5)
    good_class=(flux>=flux_min).all(0)&(flux<=flux_max).all(0)
    good_class &= (flux.max(0)<2.2*flux.min(0))&((pos>=.6*n).all(0))
    good_class &= (zscore(h,hw)>=4).all(0)
    coherent=three_gate&good_class
    return dict(grid_with_three_nights=int(all3.sum()), passing_three_night=int(three_gate.sum()),
                passing_three_night_coherent=int(coherent.sum()),
                max_coherent_snr=float(joint[coherent].max()) if coherent.any() else None)


def plots(c, stats, joint, valid, output):
    n = stats[2]
    fig, (a,b) = plt.subplots(2, 1, figsize=(11, 6.5), layout="constrained")
    z = np.where(valid, joint, np.nan)
    for ax, data, title, kw in [
        (a, (n>=3).sum(0), "Nights with ≥3 usable HSC visits", dict(cmap="viridis", vmin=0,vmax=3)),
        (b, z, "Motion-aligned difference score, ≥2 nights", dict(cmap="RdBu_r", vmin=-6,vmax=6))]:
        x, y = c.offsets.T
        im = ax.imshow(data.reshape(c.shape), origin="lower", aspect="auto",
                       extent=[min(x),max(x),min(y),max(y)], **kw)
        ax.set(xlabel="East offset at reference epoch (arcsec)",
               ylabel="North of orbit profile (arcsec)", title=title)
        fig.colorbar(im, ax=ax)
    fig.savefig(output/"search.png", dpi=165)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--warps", type=Path, required=True)
    ap.add_argument("--orbit", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--step", type=float, default=.45)
    ap.add_argument("--tiles", default="")
    ap.add_argument("--controls", nargs="*", type=float, default=[-45, -30, -20, 20, 30, 45])
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tiles = {k:v for k,v in metadata(args.warps).items()
             if not args.tiles or any(k.startswith(x) for x in args.tiles.split(","))}
    maps = preprocess(args.warps, tiles)
    rows = [dict(tile=tile,**r) for tile,rs in tiles.items() for r in rs.values()]
    if rows:
        with (args.out/"visits.csv").open("w") as f:
            writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
    c = Corridor(json.loads(args.orbit.read_text()), args.step)
    pts = c.points
    stats = scan(maps, c, pts)
    per_count = stats[2]
    score = zscore(stats[0],stats[1])
    scales = np.array([max(1., robust_sigma(z[n>=3])) if (n>=3).any() else 1. for z,n in zip(score,per_count)])
    joint = zscore(stats[0].sum(0),stats[1].sum(0))
    two = (per_count>=3).sum(0)>=2
    joint_scale = max(1.,robust_sigma(joint[two])) if two.any() else 1.
    peaks, joint, valid, passing = candidates(c, pts, stats, scales, joint_scale)
    gated_stats = tuple(arr[:, passing] for arr in stats)
    gated, _, _, _ = candidates(c, pts[passing], gated_stats, scales, joint_scale)
    passing_indexes = np.flatnonzero(passing)
    for peak in gated:
        peak["index"] = int(passing_indexes[peak["index"]])
    controls = []
    for angle in args.controls:
        blank = scan(maps,c,pts,angle)
        pk, _, v, p = candidates(c,pts,blank,scales,joint_scale,limit=5)
        controls.append(dict(rotation_deg=angle, tested=int(v.sum()), passing=int(p.sum()), peaks=pk,
                             exploration=coherence_summary(blank,scales,joint_scale)))
    rng = np.random.default_rng(574)
    indexes, = np.where(valid)
    indexes = rng.choice(indexes,min(2000,len(indexes)),replace=False)
    recovery = []
    for mag in [23.5,24.,24.36,24.75,25.,25.5]:
        f = 10**((27-mag)/2.5)
        # This injection is into the matched-filter samples, not the upstream pixels.
        # It estimates ideal centered flux recovery with the measured masks and noise.
        s,w,n,*_ = [arr[:,indexes] for arr in stats[:4]]
        j = zscore((s+f*w).sum(0),w.sum(0))/joint_scale
        per = zscore(s+f*w,w)/scales[:,None]
        hit=(j>=7)&(((per>=4)&(n>=3)).sum(0)>=2)
        recovery.append(dict(mag_ab=mag, recovered=int(hit.sum()), tested=len(hit),
                             median_joint_snr=float(np.median(j)) if len(j) else None))
    result = dict(reference_utc=REF_UTC, reference_radec_deg=c.ref.tolist(),
                  grid_step_arcsec=args.step, grid_trials=len(pts), tiles=list(tiles),
                  unique_visits=len(maps), unique_visits_per_night={
                      night: sum(next(iter(v.values()))[2]["utc"].startswith(night) for v in maps.values())
                      for night in NIGHTS},
                  grid_points_by_3visit_night=[int((per_count[k]>=3).sum()) for k in range(3)],
                  grid_points_with_two_nights=int(valid.sum()),
                  effective_searched_arcmin2=float(valid.sum()*args.step**2/3600),
                  gross_corridor_arcmin2=float(len(pts)*args.step**2/3600),
                  nominal_per_night_noise_floor=scales.tolist(), joint_noise_floor=joint_scale,
                  passing_grid_points=int(passing.sum()), passing_peaks=gated, peaks=peaks, nulls=controls,
                  exploration=coherence_summary(stats,scales,joint_scale),
                  ideal_centered_flux_injections=recovery)
    (args.out/"search.json").write_text(json.dumps(result,indent=2)+"\n")
    np.savez_compressed(args.out/"search_grid.npz", xy=pts, snr=joint, valid=valid,
                        counts=per_count, passing=passing, snr_per_night=score/scales[:, None],
                        flux_weights=stats[1], flux_weighted_sum=stats[0])
    plots(c,stats,joint,valid,args.out)
    print({k:v for k,v in result.items() if k not in ("peaks","nulls")},flush=True)
    print("Highest peaks",peaks[:5],flush=True)


if __name__ == "__main__":
    main()
