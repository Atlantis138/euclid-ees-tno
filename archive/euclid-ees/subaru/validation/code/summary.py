"""Summarize actual image sensitivity and matched-sample injection recovery."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from frozen import HERE

GROUPS = [
    ("DECam 2024 · r/i","decam/ri_imaging.json","decam-2024-season"),
    ("DECam 2024 · griz","decam/all/imaging.json","decam-2024-season"),
    ("DECam 2024 · griz, extended masks","decam/halo/imaging.json","decam-2024-season"),
    ("DECam Jan 2025 · griz","decam/all/imaging.json","decam-2025-jan"),
    ("DECam Jun 2025 · r","decam/all/imaging.json","decam-2025-season"),
    ("CFHT 2003 · central strip","cfht/2003_2006_imaging.json","cfht-2003-season"),
    ("CFHT 2004 · central strip","cfht/2003_2006_imaging.json","cfht-2004-season"),
    ("CFHT 2010 · central strip","cfht/2010_imaging.json","cfht-2010-season"),
    ("CFHT 2015 · selected images","cfht/halo/imaging.json","cfht-2015-season"),
    ("CFHT 2016 · selected images","cfht/halo/imaging.json","cfht-2016-season"),
    ("CFHT 2017 · selected images","cfht/halo/imaging.json","cfht-2017-season"),
]


def main():
    out=HERE/"results"
    data=[]
    for label,path,key in GROUPS:
        r=json.loads((out/path).read_text())[key]
        injection=r["injections"]
        depth=r["depth_r_equiv_5sigma_quantiles"]
        data.append(dict(epoch=label,distinct_exposures=r["distinct_exposures"],
                         searched_grid=r["grid_in_ellipse"],two_group_grid=r["grid_two_groups"],
                         median_5sigma_r_equiv=depth[1] if depth else None,
                         depth_p10=depth[0] if depth else None,depth_p90=depth[2] if depth else None,
                         recovered=injection["pass_count"],tested=injection["tested"],
                         coverage_scope="central strip" if "strip" in label else "configured ellipse",
                         stats_file=path))
    with (out/"epoch_summary.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11,5.6),sharey=True,layout="constrained",
                            gridspec_kw={"width_ratios":[1.0,1.15]})
    for i,r in enumerate(data):
        depth=r["median_5sigma_r_equiv"]
        color="#325d9e" if i<5 else "#895d39"
        if depth is not None:
            ax.errorbar(depth,i,xerr=[[depth-r["depth_p10"]],[r["depth_p90"]-depth]],
                        fmt="o",color=color,markersize=5)
        bx.barh(i,100*r["recovered"]/r["tested"],height=.55,color=color)
    ax.set_yticks(np.arange(len(data)),[r["epoch"] for r in data],fontsize=9)
    ax.invert_yaxis()
    ax.axvline(24.36,color=".4",linestyle="--",linewidth=1)
    ax.set(xlabel="Median 5σ r-equivalent magnitude")
    bx.set(xlabel="r=24.36 injections passing S/N gates (%)",xlim=(0,101))
    ax.grid(axis="x",alpha=.2)
    bx.grid(axis="x",alpha=.2)
    fig.savefig(out/"epoch_sensitivity.png",dpi=160)


if __name__=="__main__":
    main()
