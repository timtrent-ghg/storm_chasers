#!/usr/bin/env python3
"""Run the GridSat 6.7 um storm pipeline for one year, month by month, in parallel.

Steps
  1. split   the year's storm CSV into one CSV per month. Whole tracks are kept
             together: a storm belongs to the month in which its track starts.
  2. process each month: along-track -> shape/shells -> local -> control -> netCDF
             (scripts: storm_wv_pipeline, storm_wv_shape, storm_wv_local,
             storm_wv_control, build_monthly_nc). Finished steps are skipped, so a
             crashed or stopped run resumes where it stopped.
  3. qc      check each month's netCDF and write qc_<year>.csv; months that fail a
             check are listed at the end.

GridSat files for the year (plus one day before and two days after) must already be
in --gridsat, e.g. from:
  python3 get_gridsat.py --start "<year-1>-12-31 00:00" --end "<year+1>-01-02 21:00" --out gridsat_<year>

Examples
  python3 run_year.py --year 1995 --storms 1995.csv --gridsat gridsat_1995 --work work_1995
  python3 run_year.py --year 1995 --storms 1995.csv --gridsat gridsat_1995 --work work_1995 --months 9
  python3 run_year.py ... --test-cells 50          # quick end-to-end test on 50 storms per month

Parallel months are limited by memory (allowance GB_PER_MONTH per month, set for the
local and control steps on full months) and by CPU cores; --workers overrides the
automatic choice. Each step's peak memory is written to the month's log.
"""
import argparse, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PY = [sys.executable, "-I"]
GB_PER_MONTH = 15.0       # full 1995 months: 5 in parallel on 66 GB were killed at local
GB_RESERVED = 6.0          # desktop, OS, file cache


def total_ram_gb():
    try:
        with open("/proc/meminfo") as f:
            return int(f.readline().split()[1]) / 1e6
    except Exception:
        return 16.0


def auto_workers():
    by_mem = int((total_ram_gb() - GB_RESERVED) // GB_PER_MONTH)
    by_cpu = max(1, (os.cpu_count() or 2) - 1)
    return max(1, min(by_mem, by_cpu, 12))


# ---------------------------------------------------------------- 1. split
def split_storms(csv, year, outdir, test_cells=None, chunksize=1_000_000):
    os.makedirs(outdir, exist_ok=True)
    done = os.path.join(outdir, ".split_done")
    if os.path.exists(done):
        print("split: already done")
        return
    print("split: pass 1, start time of each track")
    first = {}
    for ch in pd.read_csv(csv, chunksize=chunksize, usecols=["cell", "datetime"], low_memory=False):
        ch["datetime"] = pd.to_datetime(ch.datetime, format="mixed")
        m = ch.groupby("cell").datetime.min()
        for c, t in m.items():
            if c not in first or t < first[c]:
                first[c] = t
    start = pd.Series(first)
    month_of = start.dt.month
    month_of = month_of[start.dt.year == year]                 # tracks that start in this year
    if test_cells:
        # random tracks spread through each month (fixed seed, so reruns pick the same ones);
        # the first N by cell id all start on day 1 and can come from one region
        month_of = month_of.groupby(month_of, group_keys=False).apply(
            lambda g: g.sample(min(test_cells, len(g)), random_state=0))
    print(f"split: {len(month_of)} tracks; pass 2, writing monthly files")
    writers = {}
    for ch in pd.read_csv(csv, chunksize=chunksize, low_memory=False):
        ch = ch[ch.cell.isin(month_of.index)]
        if ch.empty:
            continue
        ch = ch.assign(_m=ch.cell.map(month_of))
        for m, g in ch.groupby("_m"):
            path = os.path.join(outdir, f"storms_{year}-{int(m):02d}.csv")
            g.drop(columns="_m").to_csv(path, mode="a", header=not os.path.exists(path), index=False)
    open(done, "w").close()
    for f in sorted(os.listdir(outdir)):
        if f.endswith(".csv"):
            print("  ", f, sum(1 for _ in open(os.path.join(outdir, f))) - 1, "rows")


# ---------------------------------------------------------------- 2. one month
def run_month(label, storms_csv, gridsat, work, outdir):
    """Run all steps for one month; returns (label, status, seconds)."""
    t0 = time.time()
    d = os.path.join(work, label)
    os.makedirs(d, exist_ok=True)
    log = open(os.path.join(work, "logs", f"{label}.log"), "a")
    p = lambda name: os.path.join(d, name)
    steps = [
        ("along", [*PY, f"{HERE}/storm_wv_pipeline.py", storms_csv, gridsat, p("along.csv")], p("along.csv")),
        ("shape", [*PY, f"{HERE}/storm_wv_shape.py", storms_csv, gridsat, p("sh")], p("sh_shells.csv")),
        ("local", [*PY, f"{HERE}/storm_wv_local.py", storms_csv, gridsat, p("local")], p("local.nc")),
        ("control", [*PY, f"{HERE}/storm_wv_control.py", storms_csv, gridsat, p("control.nc")], p("control.nc")),
        ("netcdf", [*PY, f"{HERE}/build_monthly_nc.py", "--storms", storms_csv, "--along", p("along.csv"),
                    "--profiles", p("along_profiles.csv"), "--shape", p("sh_shape.csv"),
                    "--shells", p("sh_shells.csv"), "--local", p("local.nc"), "--control", p("control.nc"), "--out", outdir, "--label", label],
         os.path.join(outdir, f"storms_gridsat_wv_{label}.nc")),
    ]
    for name, cmd, product in steps:
        marker = p(f".{name}_done")
        if os.path.exists(marker) and os.path.exists(product):
            continue
        log.write(f"\n=== {name} {time.strftime('%Y-%m-%d %H:%M:%S')}\n"); log.flush()
        s = time.time()
        pr = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=d)
        _, status, ru = os.wait4(pr.pid, 0)
        rc = os.waitstatus_to_exitcode(status)
        peak = ru.ru_maxrss / 1e6                       # kB -> GB (Linux)
        log.write(f"=== {name} exit {rc} after {time.time() - s:.0f} s, peak memory {peak:.1f} GB\n"); log.flush()
        if rc != 0:
            why = " - killed, probably out of memory: rerun with fewer --workers" if rc == -9 else ""
            return label, f"failed at {name}{why} (see logs/{label}.log)", time.time() - t0
        open(marker, "w").close()
    return label, "ok", time.time() - t0


# ---------------------------------------------------------------- 3. QC
def qc_month(path):
    import xarray as xr
    with xr.open_dataset(path) as ds:
        n = ds.sizes["obs"]
        has_fp = float((ds.gs_npix > 0).mean())
        wv_ok = float((ds.wv_valid_frac > 0.5).mean()) if "wv_valid_frac" in ds else np.nan
        ir_min = float(ds.gs_ir_min.min()) if "gs_ir_min" in ds else np.nan
        wv_med = float(ds.wv_p50.median()) if "wv_p50" in ds else np.nan
        loc_any = ds.local_wv_clear.notnull().any(("dt_hours", "zone")) if "local_wv_clear" in ds else None
        loc_ok = float(loc_any.mean()) if loc_any is not None else np.nan
        # local coverage where the storm itself has 6.7 um data: separates real gaps in the
        # 6.7 um record (e.g. GMS-4, GOES-7 had no 6.7 um channel) from pipeline problems
        has_wv = ds.wv_valid_frac > 0.5 if "wv_valid_frac" in ds else None
        loc_wv = (float(loc_any.where(has_wv, drop=True).mean())
                  if loc_any is not None and has_wv is not None and bool(has_wv.any()) else np.nan)
    flags = []
    if has_fp < 0.6: flags.append("few footprints")
    if not np.isnan(wv_ok) and wv_ok < 0.3: flags.append("little WV data")
    if not np.isnan(ir_min) and ir_min < 160: flags.append("IR < 160 K")
    if not np.isnan(wv_med) and not (200 < wv_med < 250): flags.append("odd WV median")
    if not np.isnan(loc_wv) and loc_wv < 0.8: flags.append("local evolution sparse where WV exists")
    return dict(file=os.path.basename(path), n_obs=n, frac_footprint=round(has_fp, 3),
                frac_wv=round(wv_ok, 3), ir_min_K=round(ir_min, 1), wv_p50_median_K=round(wv_med, 1),
                frac_local=round(loc_ok, 3), frac_local_where_wv=round(loc_wv, 3), flags="; ".join(flags))


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--year", type=int, required=True)
    a.add_argument("--storms", required=True, help="the year's tracking CSV")
    a.add_argument("--gridsat", required=True, help="folder of GridSat-B1 files (subset or full)")
    a.add_argument("--work", required=True, help="working folder (intermediate files, logs)")
    a.add_argument("--out", help="folder for monthly netCDF files (default: <work>/monthly)")
    a.add_argument("--months", type=int, nargs="*", help="only these months (1-12)")
    a.add_argument("--workers", type=int, help="months in parallel (default: from RAM and cores)")
    a.add_argument("--test-cells", type=int, help="only N random tracks per month (testing; same tracks on every rerun)")
    a.add_argument("--uth-coefs", help="UTH coefficient CSV (default: uth_coef/uth_coefficients_lat60.csv)")
    a.add_argument("--uth-method", choices=["hirs_layer", "own_layer"], help="UTH layer definition (default hirs_layer)")
    a.add_argument("--uth-reference", help="sensor whose UTH coefficients are used for every satellite "
                   "(default NOAA-14, HIRS channel 12); 'native' = each satellite's own channel")
    args = a.parse_args()
    # UTH settings go to every step through the environment (read by wv_uth.py)
    if args.uth_coefs:
        os.environ["STORM_UTH_COEFS"] = os.path.abspath(os.path.expanduser(args.uth_coefs))
    if args.uth_method:
        os.environ["STORM_UTH_METHOD"] = args.uth_method
    if args.uth_reference:
        os.environ["STORM_UTH_REFERENCE"] = args.uth_reference
    import wv_uth
    print("UTH:", wv_uth.describe())
    # absolute paths: each step runs inside its month folder, so relative paths would break
    args.storms, args.gridsat, args.work = (os.path.abspath(os.path.expanduser(x))
                                            for x in (args.storms, args.gridsat, args.work))
    if args.out:
        args.out = os.path.abspath(os.path.expanduser(args.out))
    for name, path, isdir in [("--storms", args.storms, False), ("--gridsat", args.gridsat, True)]:
        if not (os.path.isdir(path) if isdir else os.path.isfile(path)):
            a.error(f"{name}: not found: {path}")

    out = args.out or os.path.join(args.work, "monthly")
    os.makedirs(os.path.join(args.work, "logs"), exist_ok=True)
    os.makedirs(out, exist_ok=True)
    sdir = os.path.join(args.work, "storms")
    split_storms(args.storms, args.year, sdir, args.test_cells)

    labels = [f"{args.year}-{m:02d}" for m in (args.months or range(1, 13))]
    jobs = [(lb, os.path.join(sdir, f"storms_{lb}.csv")) for lb in labels
            if os.path.exists(os.path.join(sdir, f"storms_{lb}.csv"))]
    workers = args.workers or auto_workers()
    print(f"process: {len(jobs)} months, {workers} in parallel "
          f"(RAM {total_ram_gb():.0f} GB, {os.cpu_count()} CPUs)")
    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_month, lb, csv, os.path.abspath(args.gridsat), os.path.abspath(args.work),
                          os.path.abspath(out)) for lb, csv in jobs]
        for f in as_completed(futs):
            lb, status, secs = f.result()
            results.append((lb, status))
            print(f"  {lb}: {status} ({secs / 3600:.1f} h)", flush=True)

    rows = []
    for lb, status in sorted(results):
        nc = os.path.join(out, f"storms_gridsat_wv_{lb}.nc")
        rows.append(dict(month=lb, status=status, **(qc_month(nc) if status == "ok" and os.path.exists(nc) else {})))
    qc = pd.DataFrame(rows)
    qc_path = os.path.join(args.work, f"qc_{args.year}.csv")
    qc.to_csv(qc_path, index=False)
    print(f"\nQC written to {qc_path}")
    print(qc.to_string(index=False))
    bad = qc[(qc.status != "ok") | (qc["flags"].fillna("") != "" if "flags" in qc else False)]
    print("\nAll months passed." if bad.empty else f"\nCheck these months: {', '.join(bad.month)}")


if __name__ == "__main__":
    main()
