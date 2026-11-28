import os; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "outputs", "figures"); os.makedirs(OUT, exist_ok=True)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.family":["Liberation Sans","DejaVu Sans"],"font.size":7,"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","pdf.fonttype":42})
W=180/25.4; fig=plt.figure(figsize=(W,W*0.66)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,180); ax.set_ylim(0,119); ax.axis("off")
G="#1a1a1a"; T="#1a1a1a"; O="#1a1a1a"; K="#1a1a1a"; P="#1a1a1a"
def box(x,y,w,h,ec,fc,title,lines,ts=8):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="square,pad=0",ec=ec,fc=fc,lw=0.8))
    ax.text(x+3,y+h-3,title,color=ec,fontsize=ts,fontweight="bold",va="top")
    for i,l in enumerate(lines): ax.text(x+3,y+h-9.5-5.2*i,l,color=K,fontsize=6.6,va="top")
def arrow(p,q,c=K,st="-|>",ls="-"):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle=st,mutation_scale=9,lw=1.0,color=c,linestyle=ls,shrinkA=0,shrinkB=0))
ax.text(2,116,"a",fontsize=11,fontweight="bold",va="top"); ax.text(8,115.6,"Three processes, one latent state",fontsize=8.5,fontweight="bold",va="top")
box(4,74,52,34,G,"#f6d9a6","Occurrence",["mineral-system criteria $\\mathbf{x}_i$","source · oxidation · pathway","alteration · trap · preservation","$z_i\\sim\\mathrm{Bernoulli}(\\psi_i)$","$\\mathrm{logit}\\,\\psi_i=\\beta_0+\\mathbf{x}_i^{\\top}\\beta$"])
box(64,74,52,34,T,"#cfdcee","Observation",["deposit scenario $\\theta$: size, depth,","density, susceptibility","survey resolution and noise","$\\Pr(y_{ig}=1\\mid z_i=1,\\theta)=p_{ig}(\\theta)$","$\\Pr(y_{ig}=1\\mid z_i=0)=\\alpha_{ig}$"])
box(124,74,52,34,O,"#f4c7c3","Test placement",["access · tenure · cover · history","$r_{im}\\sim\\mathrm{Bernoulli}(\\pi_{im})$","$r_{im}=1$: method applied","$r_{im}=0$: missing observation,","never a non-detection"])
arrow((56,91),(64,91)); arrow((124,91),(116,91))
ax.text(90,69.5,"Exploration effort enters the test-placement and observation processes only; it never enters the occurrence model.",ha="center",fontsize=6.6,color="#1a1a1a",style="italic")
ax.text(2,63,"b",fontsize=11,fontweight="bold",va="top"); ax.text(8,62.6,"Quantities defined for every spatial unit",fontsize=8.5,fontweight="bold",va="top")
bw=31.5; y=30; h=25; xs=[4,39.6,75.2,110.8,146.4]
box(xs[0],y,bw,h,G,"white","Favourability",["$F_i$ on the criteria","observed at unit $i$","Eq. (12)"],7.5)
box(xs[1],y,bw,h,G,"white","Support, bounds",["$W_i$ = observed weight","$L_i=F_iW_i$","$U_i=L_i+1-W_i$"],7.5)
box(xs[2],y,bw,h,T,"white","Detection",["$S^{\\mathrm{eff}}_i(\\theta)=$","$1-\\prod_g\\,\\left[1-p_{ig}(\\theta)\\right]$","per scenario, Eq. (7)"],7.5)
box(xs[3],y,bw,h,P,"white","Posterior",["$\\psi^{\\mathrm{post}}_i=$","$\\psi_i(1-S^{\\mathrm{eff}}_i)\\,/\\,(1-\\psi_iS^{\\mathrm{eff}}_i)$","Eq. (9)"],7.5)
box(xs[4],y,bw-0.4,h,O,"white","Opportunity",["$O_{ia}$ for action $a$","$\\psi^{\\mathrm{post}}\\times D_{ia}(\\theta)$","Eq. (14)"],7.5)
for i in range(4): arrow((xs[i]+bw,y+h/2),(xs[i+1],y+h/2))
ax.text(2,23,"c",fontsize=11,fontweight="bold",va="top"); ax.text(8,22.6,"Decision classes",fontsize=8.5,fontweight="bold",va="top")
cls=[("Discovery test","high $F$, high $W$, low $S^{\\mathrm{eff}}$",G),("Data-acquisition target","high $F$, low $W$: measure the missing criterion",O),("Method gap","low $S^{\\mathrm{eff}}$ for a scenario everywhere: change the method",T),("Effectively tested","high $S^{\\mathrm{eff}}$, no detection: $\\psi^{\\mathrm{post}}\\to 0$","#1a1a1a")]
cw=42.3
for i,(t,d,c) in enumerate(cls):
    x=4+i*(cw+1.2); ax.add_patch(FancyBboxPatch((x,3),cw,13,boxstyle="square,pad=0",ec=c,fc="white",lw=1.0))
    ax.text(x+2.2,13.6,t,color=c,fontsize=7.2,fontweight="bold",va="top")
    import textwrap
    ax.text(x+2.2,9.2,"\n".join(textwrap.wrap(d,38)) if "$" not in d else d.replace(": ",":\n",1),fontsize=6.0,va="top",color=K)
fig.savefig(OUT + "/fig1_msodm_concept.png",dpi=400,facecolor="white"); fig.savefig(OUT + "/fig1_msodm_concept.pdf")
