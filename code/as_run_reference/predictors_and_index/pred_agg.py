import sys,os,json
sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/.local/lib/python3.10/site-packages")
import numpy as np, rasterio
from pyproj import Transformer
HOME=os.path.expanduser("~"); SC=os.path.join(HOME,"sc21"); CK=os.path.join(SC,"ck")
GEOM=json.load(open(os.path.join(CK,"grid_geom.json")))

def agg_raster(path, grids, src_epsg=None, block=256):
    """One pass over `path`; accumulate count/sum/sumsq of valid pixels into each named grid lattice.
    src_epsg: assumed CRS when the file declares none (project convention)."""
    acc={g:{k:np.zeros(GEOM[g]["ncol"]*GEOM[g]["nrow"],dtype=np.float64) for k in("n","s","ss")} for g in grids}
    with rasterio.open(path) as d:
        T=d.transform; W,H=d.width,d.height; nod=d.nodata
        epsg = d.crs.to_epsg() if d.crs is not None else None
        if epsg is None: epsg = src_epsg
        assert epsg is not None, "no CRS and no assumed CRS for "+path
        tr = None if epsg==9473 else Transformer.from_crs(epsg,9473,always_xy=True)
        cx = T.c + (np.arange(W)+0.5)*T.a            # column coordinate (x or lon)
        for r0 in range(0,H,block):
            r1=min(r0+block,H); nr=r1-r0
            arr=d.read(1,window=((r0,r1),(0,W)))
            cy = T.f + (np.arange(r0,r1)+0.5)*T.e
            ok = np.isfinite(arr)
            if nod is not None: ok &= (arr!=nod)
            ok &= (arr>-9.0e4)
            if not ok.any(): continue
            jj,ii = np.nonzero(ok)
            vx = cx[ii]; vy = cy[jj]; vv = arr[jj,ii].astype(np.float64)
            if tr is not None: vx,vy = tr.transform(vx,vy)
            for g in grids:
                G=GEOM[g]; cs=G["cs"]
                ix=np.floor((vx-G["x_base"])/cs).astype(np.int64)
                iy=np.floor((vy-G["y_base"])/cs).astype(np.int64)
                m=(ix>=0)&(ix<G["ncol"])&(iy>=0)&(iy<G["nrow"])
                if not m.any(): continue
                f=iy[m]*G["ncol"]+ix[m]; v=vv[m]
                acc[g]["n"]+=np.bincount(f,minlength=acc[g]["n"].size)
                acc[g]["s"]+=np.bincount(f,weights=v,minlength=acc[g]["s"].size)
                acc[g]["ss"]+=np.bincount(f,weights=v*v,minlength=acc[g]["ss"].size)
    return acc

def save(acc,tag):
    for g,a in acc.items():
        np.savez_compressed(os.path.join(CK,f"{tag}__{g}.npz"),n=a["n"],s=a["s"],ss=a["ss"])
        print("saved",tag,g,"cells_with_data",int((a["n"]>0).sum()))
