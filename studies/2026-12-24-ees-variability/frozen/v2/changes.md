# Change and decision log (UTC)

| When | Decision or event | Reason / effect |
|---|---|---|
| 2026-12-24 04:48 | Package unpacked, `SHA256SUMS`, `audit.py`, `replay.py`, `cadence.py`, `plan.py` all reproduce the supplied checks byte for byte. | Input baseline |
| 2026-12-24 04:49 | Study kept in a locally git-excluded folder of the clone; nothing is committed or pushed. | The repository is public; the brief is private |
| 2026-12-24 04:50 | All 593 x 144 quadrant headers fetched (0.74 GB) instead of trusting the affine quadrant guesses. | Independent coverage check with the real TPV WCS |
| 2026-12-24 04:55 | Full-width strips (2048 x 401 px) are stored for each target x exposure instead of 61 px stamps. | Throughput is about 140 MB/s, so field stars, static scene and parallel empty tracks come from the same exposures |
| 2026-12-24 04:53 | Real-WCS coverage: 8,835 combinations inside a quadrant (>= 8 px from the edge), 148 edge, 111 just outside, 235 outside. No combination missing from the supplied plan. 118 unreported target-visits lie inside. | Confirms the plan independently |
| 2026-12-24 04:58 | All 9,094 strips fetched (about 85 GB in, 14 GB kept), 0 errors. Pixel statistics of primary targets not inspected. | Sealed cache |
| 2026-12-24 04:54 | Noise model checked on pilot strips: RMS map = sqrt(SCI/GAIN + (RN/GAIN)^2) to 0.3 %, so it follows the data. Pixel variances therefore use the local median RMS plus a model source term. | Avoids weights that depend on the observed flux |
| 2026-12-24 05:03 | Per-CCD ePSF tried and rejected: about 230 star images per CCD, noise area scattered from 5 to 180 px in a partial run. Replaced by one ePSF whose oversampled nodes are quadratic in focal-plane position (7,071 star images, 20 % holdout). | Holdout chi2/dof 1.58 with a 1 % error model, PSF/aperture 1.001 |
| 2026-12-24 05:06 | First engine (joint solve of scene and all exposure fluxes per patch) gave correct pulls but needed 12-23 s per track. Replaced by a scene posterior from the other visits plus a small GLS for the visit itself. | Same visit pulls to 0.1 sigma, 0.7 s per track; the template no longer uses the visit being measured |
| 2026-12-24 05:07 | Registration between exposures: 2.2 mas rms, 99th percentile 7.5 mas. Relative zero points: 0.5 % rms per exposure and per CCD; star repeatability 0.8-1.0 % per exposure at VIS 20-22. | Calibration errors are far below TNO noise (4-10 % per visit) |
| 2026-12-24 05:14 | Field stars (1,120, VIS 22.3-26) measured as static targets: visit pull width 0.96-1.06 without any calibration term. A4 therefore evaluated before the freeze. | Real sources also test PSF mismatch, flat field and CTI, which injections cannot |
| 2026-12-24 05:14 | Statistics self-test on four sets of constant injections (dev): no BH detection, p-values uniform within counting error. | Checks code path before real data |
| 2026-12-24 05:14 | Template normal equations stacked for speed; outputs identical to 1e-16. | Implementation only |
| 2026-12-24 05:34 | Holdout controls (365 fields, 4,370 empty tracks, magnitudes 24.8/25.6/26.2) pass A1-A3 with the frozen gates: visit pull half-width 1.005, >4 sigma 0.012 %, flux ratio 1.0005-1.0035, p<0.05 in 3.1-5.2 %, p<0.01 in 0.6-1.2 %. | Evaluated once with frozen parameters |
| 2026-12-24 05:34 | Second freeze (v2): adds the P1-417 script, robustness, detectability, alias, pixel-check, physical-scale and table scripts, all written before any PRIMARY, EXTENSION or CASE flux was computed. Engine, gates and Sections 1-9 of the protocol unchanged. | Closes analysis choices before unblinding |
