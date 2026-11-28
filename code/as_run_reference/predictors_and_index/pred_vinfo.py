import sys,os
sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/.local/lib/python3.10/site-packages")
import pyogrio
for src in sys.argv[1:]:
    print("=====",os.path.basename(src))
    try: lays=pyogrio.list_layers(src)
    except Exception as e: print("  ERR",type(e).__name__,str(e)[:200]); continue
    for nm,gt in lays:
        try:
            i=pyogrio.read_info(src,layer=nm); bb=i.get('total_bounds')
            print(f"  LAYER {nm} geom={gt} n={i.get('features')} crs={str(i.get('crs'))[:30]} bbox={'None' if bb is None else [round(v) for v in bb]}")
            print("    fields:",list(i.get('fields'))[:40])
        except Exception as e: print("  LAYER",nm,"ERR",type(e).__name__,str(e)[:150])
