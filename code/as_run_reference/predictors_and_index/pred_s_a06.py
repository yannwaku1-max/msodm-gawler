import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
p=os.path.join(M4,"13_HAYWARD_WORKSHOP_REVIEW","HAYWARD_STRUCTURE_SEGMENTS.gpkg")
tracks=pyogrio.read_dataframe(p,layer="hayward_workshop_linework_independent_georef")
print("georeference values:",tracks.georeference.unique(),"| n",len(tracks))
print("graphic_class:",tracks.graphic_class.value_counts().to_string())
print("pos unc m:",tracks.positional_uncertainty_m.min(),tracks.positional_uncertainty_m.max())
win=pyogrio.read_dataframe(p,layer="hayward_craton_area_as_drawn")
wgeom=shapely.union_all(win.geometry.values)
# drawing window = convex hull of (drawn craton area + all workshop linework): the figure's drawing extent
draw=shapely.convex_hull(shapely.union_all([wgeom]+list(tracks.geometry.values)))
print("window area km2",shapely.area(wgeom)/1e6,"draw-extent area km2",shapely.area(draw)/1e6)
lines=tracks.geometry.values; t=STRtree(lines)
out={}
for g in ["grid_corridor_2p5km","grid_craton_5km"]:
    cx,cy,G=centres(g); pts=shapely.points(cx,cy)
    idx=t.nearest(pts); dist=shapely.distance(pts,lines[idx]).astype(np.float32)
    inside=shapely.contains(draw,pts)
    dist[~inside]=np.nan
    out[g+"|A06_dist_to_hayward_trace_m"]=dist
    out[g+"|A06_in_drawing_window"]=inside.astype(np.int8)
    print(g,"cells inside drawing window",int(inside.sum()),"of",cx.size,"| median dist inside",float(np.nanmedian(dist)))
np.savez_compressed(os.path.join(CK,"a06.npz"),**out)
