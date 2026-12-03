"""Same-star measurements of zb08 science frames for the pupil-ghost test, with the master flat used for each frame.

For every field (OBJECT) observed in the filter with >= MIN_FLATS different master flats: stars of each frame
(OFP `_ap.txt`, snr > MIN_SNR) are matched by RA/Dec to the frame with most stars. Every measurement keeps the frame,
the master flat OFP divided it by (the `<flat>_master_f_<filter>.fits` copied into the frame directory) and the
science frame's ALT_TEL / ROT-MECH. Zero points, star means and the ghost model are left to the notebook
(`zb08_z_stars.ipynb`).

Output: ~/data/ghost/<tel>_<filter>_samestar_ghost.parquet

    python samestar_ghost.py --filter z --night-min 1340 --night-max 1368
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, match_coordinates_sky
from astropy.io import ascii

OFP = "/work/vela/oca/fits/{tel}/processed-ofp"
INDEX = os.path.expanduser("~/data/ocm_frames/{tel}")
OUT = os.path.expanduser("~/data/ghost")


def read_ap(path):
    """Columns x, y, ra, dec, mag, err, snr of an OFP `_ap.txt`, or None if missing / unreadable."""
    if not os.path.exists(path):
        return None
    try:
        t = ascii.read(path, format="fixed_width_two_line").to_pandas()
        return t[["xcenter", "ycenter", "ra", "dec", "mag", "mag_err", "snr"]].rename(columns={"xcenter": "x", "ycenter": "y", "mag_err": "err"})
    except Exception:
        return None


def flat_used(frame_dir, filt):
    """Id of the master flat OFP used for the frame (from the copy in its directory), or None."""
    f = glob.glob(f"{frame_dir}/*_master_f_{filt}.fits")
    if len(f) != 1:
        return None
    return os.path.basename(f[0])[:-len(f"_master_f_{filt}.fits")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tel", default="zb08")
    ap.add_argument("--filter", default="z")
    ap.add_argument("--night-min", type=int, default=1340)
    ap.add_argument("--night-max", type=int, default=1368)
    ap.add_argument("--min-flats", type=int, default=3)
    ap.add_argument("--min-snr", type=float, default=50)
    a = ap.parse_args()
    ofp = OFP.format(tel=a.tel)

    d = pd.concat([pd.read_parquet(f) for f in glob.glob(f"{INDEX.format(tel=a.tel)}/*.parquet")])
    d = d[d.night.astype(int).between(a.night_min, a.night_max) & (d.IMAGETYP == "science") & (d.FILTER == a.filter)].copy()
    d["base"] = d.file.map(lambda f: os.path.basename(f)[:-5])
    d["dir"] = [f"{ofp}/science/{b.split('_')[1]}/{b}" for b in d.base]
    d["flat"] = [flat_used(x, a.filter) for x in d.dir]
    d["alt"] = pd.to_numeric(d["ALT_TEL"], errors="coerce")
    d["rot"] = pd.to_numeric(d["ROT-MECH"], errors="coerce")
    d = d[d.flat.notna()]

    rows = []
    for obj, g in d.groupby("OBJECT"):
        if g.flat.nunique() < a.min_flats:
            continue
        tabs = [(r, read_ap(f"{r.dir}/{r.base}_ap.txt")) for r in g.itertuples()]
        tabs = [(r, t[t.snr > a.min_snr]) for r, t in tabs if t is not None and len(t) > 10]
        if len({r.flat for r, _ in tabs}) < a.min_flats:
            continue
        ref = max(tabs, key=lambda x: len(x[1]))[1]
        rc = SkyCoord(ref.ra.values * u.deg, ref.dec.values * u.deg)
        for r, t in tabs:
            i, s, _ = match_coordinates_sky(SkyCoord(t.ra.values * u.deg, t.dec.values * u.deg), rc)
            m = s.arcsec < 1.5
            rows.append(pd.DataFrame(dict(obj=obj, frame=r.base, night=int(r.night), flat=r.flat, alt=r.alt, rot=r.rot, star=i[m], x=t.x.values[m], y=t.y.values[m], mag=t.mag.values[m], err=t.err.values[m], snr=t.snr.values[m])))
        print(obj, len(tabs), "frames,", len({r.flat for r, _ in tabs}), "flats", flush=True)

    c = pd.concat(rows)
    c["key"] = c.obj + "_" + c.star.astype(str)
    os.makedirs(OUT, exist_ok=True)
    c.to_parquet(f"{OUT}/{a.tel}_{a.filter}_samestar_ghost.parquet")
    print("saved", len(c), "measurements of", c.key.nunique(), "stars in", c.obj.nunique(), "fields,", c.frame.nunique(), "frames")


if __name__ == "__main__":
    main()
