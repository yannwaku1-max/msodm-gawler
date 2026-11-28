import sys, os
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
HOME = os.path.expanduser('~')
S = HOME + '/mnt/NGEA competiton/NGEA_GEOLOGICAL_STAGE2_v1'
M1 = S + '/21_ML_OCCURRENCE_MODELLING_v1'
R = S + '/21_ML_OCCURRENCE_MODELLING_v2/09_ML_AUDIT/REPRODUCIBILITY_PACKAGE'
OUT = S + '/26_ML_TECHNICAL_ANNEX_v1'
FIG = OUT + '/FIGURES'
os.makedirs(FIG, exist_ok=True)
os.makedirs(OUT + '/PROCESSING', exist_ok=True)
NAVY='#1F3864'; DEEP='#376092'; TEAL='#1D6F8B'; RED='#8B1D1D'; GREY='#697A82'
C_A03='#2B6CB0'; C_A04='#C05621'; C_B03='#6B46C1'
PALE='#E7ECF1'; FAINT='#F4F6F8'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family']='sans-serif'
plt.rcParams['font.sans-serif']=['Liberation Sans','DejaVu Sans']
plt.rcParams['axes.edgecolor']='#AAB4BE'
plt.rcParams['axes.labelcolor']='#263B48'
plt.rcParams['xtick.color']='#5A6672'; plt.rcParams['ytick.color']='#5A6672'
plt.rcParams['text.color']='#1A1A1A'
