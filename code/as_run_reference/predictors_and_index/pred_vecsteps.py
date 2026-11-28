import sys,os,json
sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/.local/lib/python3.10/site-packages")
import numpy as np, pandas as pd, pyogrio, shapely, geopandas as gpd
from shapely import STRtree
from rasterio.features import rasterize
from rasterio.transform import Affine
HOME=os.path.expanduser("~"); SC=os.path.join(HOME,"sc21"); CK=os.path.join(SC,"ck")
ROOT=os.path.join(HOME,"mnt","NGEA competiton"); S2=os.path.join(ROOT,"NGEA_GEOLOGICAL_STAGE2_v1")
M4=os.path.join(S2,"18_MODULE4_REGIONAL_TO_NGEA_GEOLOGY_v1")
GEOM=json.load(open(os.path.join(CK,"grid_geom.json")))
def tform(g):
    G=GEOM[g]; cs=G["cs"]
    # lattice row 0 is the SOUTHERN row (y = y_base + 0.5cs); rasterio wants north-up
    top=G["y_base"]+G["nrow"]*cs
    return Affine(cs,0,G["x_base"],0,-cs,top),G
def to_lattice(arr,G):
    "flip a north-up raster array to lattice row order (row 0 = south)"
    return np.flipud(arr).reshape(-1)
def centres(g):
    G=GEOM[g]; cs=G["cs"]
    ix,iy=np.meshgrid(np.arange(G["ncol"]),np.arange(G["nrow"]))
    return (G["x_base"]+(ix.ravel()+0.5)*cs),(G["y_base"]+(iy.ravel()+0.5)*cs),G
