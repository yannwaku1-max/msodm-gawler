import os,sys
USER_SITE="/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/.local/lib/python3.10/site-packages"
if USER_SITE not in sys.path: sys.path.insert(0,USER_SITE)
HOME=os.path.expanduser("~")
ROOT=os.path.join(HOME,"mnt","NGEA competiton")
S2=os.path.join(ROOT,"NGEA_GEOLOGICAL_STAGE2_v1")
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1")
GRID=os.path.join(M21,"17_APPLICATION_REGISTER","06_GIS_LAYERS")
SC=os.path.join(HOME,"sc21")
