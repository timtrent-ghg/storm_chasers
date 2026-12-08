"""Print the variable table (Appendix A of netcdf_file_guide.md) for a monthly file.

Usage: python3 docs/make_variable_table.py storms_gridsat_wv_YYYY-MM.nc > table.md
"""
import sys
import xarray as xr

d = xr.open_dataset(sys.argv[1])
print("| Variable | Dimensions | Type | Units | GridSat source | Description |")
print("|---|---|---|---|---|---|")
for v in d.data_vars:
    a = d[v].attrs
    if a.get("source") == "tracking CSV":
        continue
    desc = a.get("long_name", "").replace("|", "/")
    print(f"| `{v}` | {', '.join(d[v].dims)} | {d[v].dtype} | {a.get('units', '')} | {a.get('source_variable', '')} | {desc} |")
