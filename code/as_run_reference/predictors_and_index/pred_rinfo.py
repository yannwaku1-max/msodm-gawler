import sys,os
sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/.local/lib/python3.10/site-packages")
import rasterio
for src in sys.argv[1:]:
    print("=====",os.path.basename(src))
    try:
        with rasterio.open(src) as d:
            c=d.crs; t=d.transform; b=d.bounds
            print(f"  drv={d.driver} {d.width}x{d.height} b={d.count} dt={d.dtypes[0]} nodata={d.nodata}")
            try: print(f"  crs={c.to_epsg() if c else None} | {str(c)[:70]}")
            except Exception: print("  crs=?",str(c)[:70])
            print(f"  cell={abs(t.a):.6g} x {abs(t.e):.6g}  bounds=[{b.left:.1f},{b.bottom:.1f},{b.right:.1f},{b.top:.1f}]")
    except Exception as e: print("  ERR",type(e).__name__,str(e)[:200])
