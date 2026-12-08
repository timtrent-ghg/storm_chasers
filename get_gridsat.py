#!/usr/bin/env python3
"""Download GridSat-B1 files from NCEI over HTTPS, subset them, and zip each day.

For each 3-hourly time in the range:
  1. download the full file from the NCEI access page (HTTPS, with retries)
  2. keep only irwin_cdr, irwvp, satid_wv, satid_ir, satlon, satlat, satname, 60S-60N;
     BTs packed to int16, satid_* kept as the source's packed int8
     (0.01 K steps) -> roughly 10-15 MB per file instead of ~35 MB
  3. delete the full download
Then each complete day (8 files) is zipped to GRIDSAT-B1_subset_YYYYMMDD.zip.

Re-running is safe: finished files and zips are skipped.

Examples
  python3 get_gridsat.py                                   # 14-17 Sep 1995 (default)
  python3 get_gridsat.py --start "1995-09-11 18:00" --end "1995-09-20 21:00"
  python3 get_gridsat.py --start 1995-09-15 --end "1995-09-15 21:00" --out gs_test

Requires: xarray, netCDF4 (or h5netcdf), numpy, pandas. No other packages.
"""
import argparse
import os
import sys
import time
import urllib.request
import urllib.error
import zipfile

import pandas as pd
import xarray as xr

URL = ("https://www.ncei.noaa.gov/data/geostationary-ir-channel-brightness-"
       "temperature-gridsat-b1/access/{y}/{f}")
VARS = ["irwin_cdr", "irwvp", "satid_wv", "satid_ir", "satlon", "satlat", "satname"]
LAT_MAX = 60.0
PACK = True          # int16 at 0.01 K; set by --no-pack to write float32 instead


def fname(t):
    return f"GRIDSAT-B1.{t:%Y.%m.%d.%H}.v02r01.nc"


def download(url, dest, tries=6, timeout=300):
    """Stream url to dest; retry with growing waits. Returns True on success."""
    for attempt in range(1, tries + 1):
        tmp = dest + ".part"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "gridsat-subset/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as fh:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fh.write(chunk)
            os.replace(tmp, dest)
            return True
        except urllib.error.HTTPError as e:
            if e.code == 404:
                print(f"  not on server (404): {url}")
                return False
            msg = f"HTTP {e.code}"
        except Exception as e:                       # timeouts, resets, DNS, ...
            msg = str(e)[:100]
        if os.path.exists(tmp):
            os.remove(tmp)
        wait = 60 * attempt
        print(f"  attempt {attempt}/{tries} failed ({msg}); waiting {wait} s")
        time.sleep(wait)
    return False


def subset(src, dest):
    """Keep the variables the pipeline needs, 60S-60N, packed to int16."""
    ids = [v for v in ("satid_wv", "satid_ir") if v in VARS]
    with xr.open_dataset(src) as ds:
        keep = [v for v in VARS if v in ds and v not in ids]
        out = ds[keep].sel(lat=slice(-LAT_MAX, LAT_MAX)).load()
    with xr.open_dataset(src, mask_and_scale=False) as raw:   # satid_* stay packed int8 bytes
        for v in ids:
            if v in raw:
                out[v] = raw[v].sel(lat=slice(-LAT_MAX, LAT_MAX)).load()
    for v in out.variables:                      # drop packing inherited from the source file
        out[v].encoding = {}
        out[v].attrs.pop("valid_range", None)    # source valid_range is in different packed units
        out[v].attrs.pop("missing_value", None)
        out[v].attrs.pop("_FillValue", None)
    if PACK:
        enc = {v: {"zlib": True, "complevel": 4, "dtype": "int16", "scale_factor": 0.01,
                   "add_offset": 250.0, "_FillValue": -32768} for v in ["irwin_cdr", "irwvp"]}
    else:
        enc = {v: {"zlib": True, "complevel": 4, "dtype": "float32"} for v in ["irwin_cdr", "irwvp"]}
    for v in ids:
        if v in out:
            enc[v] = {"zlib": True, "complevel": 4, "dtype": "int8", "_FillValue": None}
    out.attrs["subset_note"] = ", ".join(VARS) + "; 60S-60N; BTs int16 at 0.01 K; satid_* packed int8 as in source"
    tmp = dest + ".part"
    out.to_netcdf(tmp, encoding=enc)
    os.replace(tmp, dest)


def check(path, verbose=False):
    """Integrity check: opens, has both channels, plausible IR coverage and range.
    Returns True/False; with verbose=True prints the reason for a failure."""
    def fail(msg):
        if verbose:
            print(f"  check failed: {msg}")
        return False
    try:
        with xr.open_dataset(path) as ds:
            missing = [v for v in ("irwin_cdr", "irwvp") if v not in ds]
            if missing:
                return fail(f"missing variables {missing}")
            ir = ds["irwin_cdr"].load()
            frac = float(ir.notnull().mean())
            if frac < 0.5:
                return fail(f"only {frac:.0%} of IR pixels valid")
            out = int(((ir < 140) | (ir > 375)).sum())
            nval = int(ir.notnull().sum())
            if out > 0.001 * nval:                      # more than 0.1% implausible -> broken file
                return fail(f"{out} IR pixels outside 140-375 K")
            if out and verbose:
                print(f"  note: {out} isolated IR pixel(s) outside 140-375 K (kept; masked by the pipeline)")
            return True
    except Exception as e:
        return fail(f"{type(e).__name__}: {e}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--start", default="1995-09-14 00:00")
    p.add_argument("--end", default="1995-09-17 21:00")
    p.add_argument("--out", default="gridsat_subset")
    p.add_argument("--keep-full", action="store_true", help="keep the full downloaded files too")
    p.add_argument("--no-zip", action="store_true")
    p.add_argument("--no-pack", action="store_true", help="write float32 instead of int16 (larger files)")
    p.add_argument("--diagnose", metavar="FILE", help="run the check on one file and print details, then exit")
    a = p.parse_args()
    global PACK
    PACK = not a.no_pack
    if a.diagnose:
        ok = check(a.diagnose, verbose=True)
        with xr.open_dataset(a.diagnose) as ds:
            for v in ("irwin_cdr", "irwvp"):
                if v in ds:
                    x = ds[v]
                    print(f"{v}: dims {dict(x.sizes)}, valid {float(x.notnull().mean()):.1%}, "
                          f"min {float(x.min()):.2f}, max {float(x.max()):.2f}")
                    print(f"  attrs: { {k: x.attrs[k] for k in x.attrs if k in ('valid_range', 'missing_value', 'units')} }")
                    print(f"  encoding: { {k: x.encoding.get(k) for k in ('dtype', 'scale_factor', 'add_offset', '_FillValue', 'missing_value')} }")
        print("check:", "OK" if ok else "FAILED")
        return 0 if ok else 1

    os.makedirs(a.out, exist_ok=True)
    full_dir = os.path.join(a.out, "full")
    os.makedirs(full_dir, exist_ok=True)
    times = pd.date_range(a.start, a.end, freq="3h")
    print(f"{len(times)} times, {a.start} to {a.end} -> {a.out}")

    failed = []
    for t in times:
        f = fname(t)
        dest = os.path.join(a.out, f)
        if os.path.exists(dest) and check(dest):
            print("skip", f)
            continue
        full = os.path.join(full_dir, f)
        print("get ", f)
        if not (os.path.exists(full) and check(full)):
            if not download(URL.format(y=t.year, f=f), full):
                failed.append(f)
                continue
        try:
            subset(full, dest)
        except Exception as e:
            print(f"  subset failed: {e}")
            failed.append(f)
            continue
        if not check(dest, verbose=True):
            print("  subset file failed check (kept for inspection: " + dest + ")")
            failed.append(f)
            continue
        if not a.keep_full:
            os.remove(full)
        print(f"  ok  {os.path.getsize(dest) / 1e6:.1f} MB")
        time.sleep(2)                                    # be gentle with the server

    if not a.keep_full and not os.listdir(full_dir):
        os.rmdir(full_dir)

    if not a.no_zip:
        for day, ts in pd.Series(times, index=times).groupby(times.normalize()):
            files = [fname(t) for t in ts]
            have = [f for f in files if os.path.exists(os.path.join(a.out, f))]
            zpath = os.path.join(a.out, f"GRIDSAT-B1_subset_{day:%Y%m%d}.zip")
            if not have:
                continue
            if len(have) < len(files):
                print(f"zip  {day:%Y-%m-%d}: {len(have)}/{len(files)} files - zipping what exists")
            with zipfile.ZipFile(zpath, "w", compression=zipfile.ZIP_STORED) as z:
                for f in have:
                    z.write(os.path.join(a.out, f), arcname=f)
            print(f"zip  {zpath}  {os.path.getsize(zpath) / 1e6:.0f} MB, {len(have)} files")

    print("\nDone.", "All files OK." if not failed else f"FAILED ({len(failed)}): " + ", ".join(failed))
    if failed:
        print("Re-run the same command later to fetch only the missing files.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
