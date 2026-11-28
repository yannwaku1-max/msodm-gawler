import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.spatial import cKDTree
p=os.path.join(M4,"05_STRUCTURE","module4_structural_hierarchy_EPSG9473.gpkg")
d=pyogrio.read_dataframe(p,layer="first_order")
d=d[d.trace_resolvability=="single resolvable trace"].reset_index(drop=True)
az=d.mean_axial_azimuth_deg.values.astype(float); G_=d.geometry.values
print("first_order resolvable",len(d),"az nan",int(np.isnan(az).sum()))
raw=0; pts=[]; npair=0
for i in range(len(d)):
    for j in range(i+1,len(d)):
        if not shapely.intersects(G_[i],G_[j]): continue
        a=abs(az[i]-az[j]) % 180.0; a=min(a,180.0-a)
        gi=shapely.intersection(G_[i],G_[j])
        ps=shapely.get_parts(shapely.extract_unique_points(gi)); raw+=len(ps)
        if np.isnan(a) or a<20.0: continue      # coincident / sub-parallel linework, not a crossing
        npair+=1
        for pt in ps: pts.append((pt.x,pt.y))
pts=np.array(pts) if pts else np.zeros((0,2))
print("raw intersection vertices",raw,"| crossing pairs (az diff >=20 deg)",npair,"| points before dedupe",len(pts))
# dedupe: greedy 2.5 km clustering (half the craton cell)
keep=[]
if len(pts):
    kt=cKDTree(pts); used=np.zeros(len(pts),bool)
    for i in np.argsort(pts[:,0]):
        if used[i]: continue
        nb=kt.query_ball_point(pts[i],2500.0); used[np.array(nb)]=True; keep.append(pts[i])
keep=np.array(keep) if keep else np.zeros((0,2))
print("deduped crossing nodes (2.5 km)",len(keep))
np.save(os.path.join(CK,"A05_nodes.npy"),keep)
g="grid_craton_5km"; cx,cy,G=centres(g)
kt=cKDTree(keep); cnt=np.array([len(x) for x in kt.query_ball_point(np.c_[cx,cy],10000.0)],dtype=np.float32)
print("A05 nonzero cells",int((cnt>0).sum()),"max",float(cnt.max()),"mean",float(cnt.mean()))
np.savez_compressed(os.path.join(CK,"a05.npz"),cnt=cnt)
