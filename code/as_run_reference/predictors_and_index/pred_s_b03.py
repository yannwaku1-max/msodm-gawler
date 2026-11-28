import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
p=os.path.join(M4,"04_MAGMATIC","module4_magmatic_suites_EPSG9473.gpkg")
d=pyogrio.read_dataframe(p,layer="magmatic_bodies_all_evidence_classes_tagged")
d=d[d.suite_key.isin(["hiltaba","grv"])].copy()
print("hiltaba+grv bodies",len(d)); print(d.groupby(["suite_key","evidence"]).size().to_string())
EXP=d[d.evidence=="mapped"].geometry.values
INT=d[d.evidence.isin(["interpreted","inferred"])].geometry.values
print("exposed",len(EXP),"interpreted/inferred",len(INT))
cov=os.path.join(M4,"07_COVER_BIAS","module4_cover_observation_EPSG9473.gpkg")
gdp=pyogrio.read_dataframe(cov,layer="cover__gdp00034_evidence_basis")
solid=shapely.union_all(gdp.geometry.values)
print("solid-geology interpretation window km2",shapely.area(solid)/1e6)
out={}
for g in GEOM:
    tr,G=tform(g); cs=G["cs"]; sub=5
    trs=Affine(cs/sub,0,G["x_base"],0,-cs/sub,G["y_base"]+G["nrow"]*cs)
    sh=(G["nrow"]*sub,G["ncol"]*sub)
    for nm,geoms in [("exposed",EXP),("interpreted",INT)]:
        a=rasterize(((gg,1) for gg in geoms),out_shape=sh,transform=trs,fill=0,dtype="uint8")
        a=np.flipud(a).reshape(G["nrow"],sub,G["ncol"],sub).mean(axis=(1,3)).astype(np.float32)
        out[f"{g}|B03_hiltaba_grv_{nm}_frac"]=a.reshape(-1)
    sw=rasterize([(solid,1)],out_shape=(G["nrow"],G["ncol"]),transform=tr,fill=0,dtype="uint8")
    out[f"{g}|B03_solid_geology_window"]=to_lattice(sw,G).astype(np.int8)
    e=out[f"{g}|B03_hiltaba_grv_exposed_frac"]; i=out[f"{g}|B03_hiltaba_grv_interpreted_frac"]
    print(g,"exposed>0",int((e>0).sum()),"interp>0",int((i>0).sum()),"solid window cells",int(out[f'{g}|B03_solid_geology_window'].sum()))
np.savez_compressed(os.path.join(CK,"b03.npz"),**out)
