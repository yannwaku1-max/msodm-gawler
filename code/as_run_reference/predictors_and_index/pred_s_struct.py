import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.spatial import cKDTree
p=os.path.join(M4,"05_STRUCTURE","module4_structural_hierarchy_EPSG9473.gpkg")
L={}
for lyr in ["first_order","second_order","third_order"]:
    d=pyogrio.read_dataframe(p,layer=lyr)
    d=d[d.trace_resolvability=="single resolvable trace"].copy()
    L[lyr]=d; print(lyr,len(d))
RANK={"third_order":1,"second_order":2,"first_order":3}
res={}
for g in GEOM:
    tr,G=tform(g); sh=(G["nrow"],G["ncol"])
    rank=np.zeros(G["nrow"]*G["ncol"],dtype=np.int8)
    for lyr,rk in RANK.items():
        a=rasterize(((geom,1) for geom in L[lyr].geometry),out_shape=sh,transform=tr,fill=0,all_touched=True,dtype="uint8")
        rank=np.maximum(rank,(to_lattice(a,G)*rk).astype(np.int8))
    res.setdefault(g,{})["A04_max_structural_rank"]=rank
    # D02 distance to nearest 2nd-order-or-higher
    hi=pd.concat([L["first_order"],L["second_order"]]).geometry.values
    t=STRtree(hi); cx,cy,_=centres(g)
    pts=shapely.points(cx,cy)
    idx=t.nearest(pts)
    res[g]["D02_dist_to_ge2nd_order_m"]=shapely.distance(pts,hi[idx]).astype(np.float32)
    # observation-side: mapped structure length density (ALL resolvable entities) km per km2
    allg=pd.concat([L[k] for k in L]).geometry
    # length density via rasterising each line at the lattice and weighting by segment length is costly;
    # use a kernel count of vertices-free proxy: total length within cs-radius via buffer-free clip
    res[g]["_dummy"]=None; del res[g]["_dummy"]
    print(g,"rank hist",np.bincount(rank.astype(np.int64)),"D02 med",float(np.median(res[g]["D02_dist_to_ge2nd_order_m"])))
# A05 first-order intersections, craton 5 km only, 10 km radius kernel count
fo=L["first_order"].geometry.values
pts=[]
for i in range(len(fo)):
    for j in range(i+1,len(fo)):
        if shapely.intersects(fo[i],fo[j]):
            gi=shapely.intersection(fo[i],fo[j])
            for pt in shapely.get_parts(shapely.extract_unique_points(gi)): pts.append((pt.x,pt.y))
pts=np.array(pts) if pts else np.zeros((0,2))
print("first-order intersection points",len(pts))
np.save(os.path.join(CK,"A05_intersection_points.npy"),pts)
g="grid_craton_5km"; cx,cy,G=centres(g)
if len(pts):
    kt=cKDTree(pts); cnt=np.array([len(x) for x in kt.query_ball_point(np.c_[cx,cy],10000.0)],dtype=np.float32)
else: cnt=np.zeros(cx.size,dtype=np.float32)
res[g]["A05_firstorder_intersection_count_10km"]=cnt
print("A05 nonzero cells",int((cnt>0).sum()),"max",float(cnt.max()))
np.savez_compressed(os.path.join(CK,"struct.npz"),**{f"{g}|{k}":v for g,dd in res.items() for k,v in dd.items()})
print("saved")
