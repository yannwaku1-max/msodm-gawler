import sys, os
sys.path.insert(0,os.path.expanduser('~/.local/lib/python3.10/site-packages'))
HOME=os.path.expanduser('~'); ROOT=HOME+'/mnt/NGEA competiton'
S2=ROOT+'/NGEA_GEOLOGICAL_STAGE2_v1'
M1=S2+'/21_ML_OCCURRENCE_MODELLING_v1'; M2=S2+'/21_ML_OCCURRENCE_MODELLING_v2'
M4=S2+'/18_MODULE4_REGIONAL_TO_NGEA_GEOLOGY_v1'
V3K=S2+'/22_K3_K5_INTEGRATION_v3'; SWM=S2+'/23_SOUTHWEST_ASSESSMENT_v1'
V1=S2+'/24_PROXY_INTEGRATION_AND_INFLUENCE_v1'; V2=S2+'/24_PROXY_INTEGRATION_AND_INFLUENCE_v2'
V3=S2+'/24_PROXY_INTEGRATION_AND_INFLUENCE_v3'
DECK=S2+'/19_NGEA_PRESENTATION_v2'; PKG=M2+'/31_FINAL_PACKAGE_v2'
ASS=M2+'/05_ASSESSMENT'; TGT=M2+'/06_TARGETS'; WORK=HOME+'/work22'
GRID='craton_5km'; BUF=25000.0; C_PEN=0.25; TOL=1e-10
ATTR=('NGEA 2027, team bana kongo 2, University of Kinshasa; students Ridi, Kula, Hubert, Grace; '
      'mentor Yann Waku Mpaka. MSODM after Mpaka et al., in preparation - not a peer-reviewed method.')
