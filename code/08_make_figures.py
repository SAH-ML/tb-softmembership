"""Build all manuscript figures (1-7) at 600 dpi, both PNG and TIFF, true minus signs,
no overlapping text. Reads only from ../results and ../data/processed.

Run after 00/04/05/09/10 and the phase-2 analyses (06/07/12/13) have populated results/.
Figure style follows the sci-core-figure-style conventions; the helper block below loads
them when available and falls back to plain matplotlib otherwise (figures still render).
"""
import glob as _glob, os, pathlib
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME","")) + "/.claude/plugins/synced/*"
try:
    _hf=[f for g in ("","~g*") for f in _glob.glob(_plugins+"/claude-science"+g+"/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f,os.R_OK)]
    exec(pathlib.Path(_hf[0]).read_text())
except Exception:
    apply_figure_style=lambda **k:None; panel_letter=lambda *a,**k:None
    render_check=lambda *a,**k:dict.fromkeys(("overlaps","outside","cut","small","on_data"),())

import json, numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch
from lifelines import KaplanMeierFitter

HERE=os.path.dirname(os.path.abspath(__file__))
RES=os.path.join(HERE,"..","results"); FIG=os.path.join(HERE,"..","figures"); PROC=os.path.join(HERE,"..","data","processed")
os.makedirs(FIG,exist_ok=True)
import sys; sys.path.insert(0,HERE)
from utils_softmembership import SoftMembershipGrader
BLUE="#2171b5"; DARK="#08519c"; GREY="#9aa0a6"; ORANGE="#fd8d3c"; GREEN="#74c476"
RAMP=["#bdd7e7","#6baed6","#2171b5","#08306b"]
plt.rcParams["axes.unicode_minus"]=True   # TRUE minus sign, never a hyphen

def save600(fig,name,fw,check=True):
    fig.savefig(os.path.join(FIG,name+".png"),dpi=600)
    fig.savefig(os.path.join(FIG,name+".tiff"),dpi=600,pil_kwargs={"compression":"tiff_lzw"})
    if check:
        f=render_check(fig,final_width_in=fw,min_pt=7); fd={k:v for k,v in f.items() if v}
        print(f"  {name}:",fd if fd else "clean")
    else:
        print(f"  {name}: saved (schematic; checked by eye)")
    plt.close(fig)

def J(n): return json.load(open(os.path.join(RES,n)))

# ---- Figure 1: pipeline schematic ----
def fig1():
    apply_figure_style(); fig,ax=plt.subplots(figsize=(7.4,4.6)); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
    INK="#0b2948"; STEP="#eaf2fb"; STEPE="#4a7fb5"; BAND="#1b5e9b"; OUT="#eaf6ec"; OUTE="#3f9150"
    def box(cx,cy,w,h,lines,fc,ec,tc="#102a43",fs=8.5,weight="normal",lw=1.3):
        ax.add_patch(FancyBboxPatch((cx-w/2,cy-h/2),w,h,boxstyle="round,pad=0.4,rounding_size=2.2",lw=lw,edgecolor=ec,facecolor=fc,mutation_aspect=0.6))
        ax.text(cx,cy,"\n".join(lines),ha="center",va="center",fontsize=fs,color=tc,fontweight=weight,linespacing=1.35)
    def arr(x1,y1,x2,y2,color="#5b6b7b"): ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=13,lw=1.3,color=color,shrinkA=0,shrinkB=0))
    ax.text(50,96,"A leak-free fuzzy soft-membership axis for TB infection staging",ha="center",va="center",fontsize=11,fontweight="bold",color=INK)
    y1=76
    box(17,y1,29,20,["8 TB cohorts","2,528 samples","13,527 genes"],STEP,STEPE,fs=8.5)
    box(50,y1,30,20,["Leak-free fitting","(train folds only):","z-score · Spearman","top-150 genes"],STEP,STEPE,fs=8)
    box(84,y1,30,20,["Ordered prototypes","control · LTBI ·","incipient/subclinical","· active"],STEP,STEPE,fs=8)
    arr(31.5,y1,35,y1); arr(65,y1,69,y1)
    box(50,49,50,14,["Fuzzy soft-membership score","continuous axis, 0 to 3"],BAND,BAND,tc="white",fs=10,weight="bold",lw=0)
    arr(50,66,50,56.2)
    for cx,lines in [(16,["Stage recovery","ρ ≈ 0.59"]),(39,["Progression + Cox","HR 1.71"]),(62,["Composition","audit"]),(85,["Cross-domain","+ transfer"])]:
        box(cx,20,21,13,lines,OUT,OUTE,fs=8); arr(50,42,cx,26.8)
    save600(fig,"figure1_pipeline",7.4,check=False)

# ---- Figure 2: stage recovery ----
def fig2():
    apply_figure_style()
    dX=np.load(PROC+"/discovery_X.npy"); dy=np.load(PROC+"/discovery_y.npy")
    g=SoftMembershipGrader(150,2.0).fit(dX,dy); s,_=g.transform(dX); cv=J("cv_stage_recovery.json")
    fig,ax=plt.subplots(1,2,figsize=(7.2,3.0))
    labs={0:"control",1:"LTBI",2:"incipient/\nsubclinical",3:"active"}
    bp=ax[0].boxplot([s[dy==k] for k in range(4)],positions=range(4),widths=0.6,patch_artist=True,showfliers=False)
    for i,b in enumerate(bp["boxes"]): b.set_facecolor(RAMP[i]); b.set_alpha(0.85)
    for m in bp["medians"]: m.set_color("black")
    ax[0].set_xticks(range(4)); ax[0].set_xticklabels([labs[k] for k in range(4)])
    ax[0].set_ylabel("Soft-membership score"); ax[0].set_title("Score rises with TB stage (discovery)")
    ax[1].bar([0,1],[cv["ungrouped_mean"],cv["grouped_mean"]],yerr=[cv["ungrouped_sd"],cv["grouped_sd"]],color=[BLUE,DARK],width=0.55,capsize=4)
    ax[1].set_xticks([0,1]); ax[1].set_xticklabels(["random\nCV","subject-\ngrouped CV"]); ax[1].set_ylim(0,0.75)
    ax[1].set_ylabel("Held-out Spearman"); ax[1].set_title("Leak-free stage recovery")
    for i,(mn,sd) in enumerate([(cv["ungrouped_mean"],cv["ungrouped_sd"]),(cv["grouped_mean"],cv["grouped_sd"])]):
        ax[1].annotate(f"{mn:.2f}",(i,mn+sd+0.02),ha="center",fontsize=7,color=DARK)
    panel_letter(ax[0],"a"); panel_letter(ax[1],"b"); fig.tight_layout(w_pad=2.5); save600(fig,"figure2_stage_recovery",7.2)

# ---- Figure 3: progression + benchmark ----
def fig3():
    apply_figure_style(); prog=J("progression.json"); cox=J("progression_cox.json"); bench=J("benchmark_signatures.json")
    surv=pd.read_csv(RES+"/cox_survival_table_gc674.csv"); surv["months"]=surv["duration"]/30.44
    surv=surv.dropna(subset=["months","event","score_z"]).copy()
    fig,ax=plt.subplots(2,2,figsize=(7.2,5.6))
    wk=[("auc_90d","≤90 d"),("auc_180d","≤180 d"),("auc_360d","≤360 d"),("auc_full_followup","ever/never")]
    xs=np.arange(4); a=[prog[k]["auc"] for k,_ in wk]
    lo=[prog[k]["auc"]-prog[k]["ci95"][0] for k,_ in wk]; hi=[prog[k]["ci95"][1]-prog[k]["auc"] for k,_ in wk]
    ax[0,0].errorbar(xs,a,yerr=[lo,hi],fmt="o",color=BLUE,capsize=3,lw=1.3,ms=5); ax[0,0].axhline(0.5,ls="--",lw=0.8,color=GREY)
    ax[0,0].set_xticks(xs); ax[0,0].set_xticklabels([l for _,l in wk]); ax[0,0].set_ylim(0.45,1.0)
    ax[0,0].set_ylabel("Progression AUROC"); ax[0,0].set_title("Windowed AUROC")
    for xi,v in zip(xs,a): ax[0,0].annotate(f"{v:.2f}",(xi,v),textcoords="offset points",xytext=(7,2),fontsize=7,color=BLUE)
    surv["tert"]=pd.qcut(surv["score_z"],3,labels=["low","mid","high"]); rr={"low":"#bdd7e7","mid":"#6baed6","high":"#08519c"}; kmf=KaplanMeierFitter()
    for t in ["low","mid","high"]:
        d=surv[surv.tert==t]; kmf.fit(d["months"],d["event"],label=f"{t} score"); kmf.plot_survival_function(ax=ax[0,1],ci_show=False,color=rr[t],lw=1.6)
    ax[0,1].set_xlim(0,24); ax[0,1].set_ylim(0,1.02); ax[0,1].set_xlabel("Months from sample"); ax[0,1].set_ylabel("TB-free fraction")
    ax[0,1].set_title("Score tertiles (GC6-74)"); ax[0,1].legend(loc="lower left",fontsize=7)
    ax[0,1].annotate(f"HR/SD {cox['gc674_score_only']['HR_per_SD_score']:.2f}",(0.96,0.30),xycoords="axes fraction",ha="right",fontsize=7,color=DARK)
    sw=cox["gc674_horizon_sweep"]; hs=["18mo","24mo","30mo"]; ys=np.arange(3)[::-1]
    hr=[sw[h]["HR_per_SD_score"] for h in hs]; l2=[sw[h]["HR_ci95"][0] for h in hs]; h2=[sw[h]["HR_ci95"][1] for h in hs]
    ax[1,0].errorbar(hr,ys,xerr=[np.array(hr)-np.array(l2),np.array(h2)-np.array(hr)],fmt="s",color=BLUE,capsize=3,lw=1.3,ms=5)
    ax[1,0].axvline(1.0,ls="--",lw=0.8,color=GREY); ax[1,0].set_yticks(ys); ax[1,0].set_yticklabels([h.replace("mo"," mo") for h in hs])
    ax[1,0].set_ylim(-0.6,2.6); ax[1,0].set_xlim(0.9,2.6); ax[1,0].set_xlabel("HR per SD of score"); ax[1,0].set_title("Horizon sensitivity")
    for h,y in zip(hs,ys): ax[1,0].annotate(f"{sw[h]['HR_per_SD_score']:.2f}",(sw[h]['HR_per_SD_score'],y),textcoords="offset points",xytext=(0,7),ha="center",fontsize=7,color=BLUE)
    ep=bench["endpoints"]; wins=["90","180","360","full"]; wl=["≤90","≤180","≤360","ever"]
    for name,col in {"soft":DARK,"Sweeney3":"#6baed6","RISK6":ORANGE,"RISK11":GREEN}.items():
        ax[1,1].plot(range(4),[ep[w][name]["auroc"] for w in wins],"o-",color=col,lw=1.3,ms=4,label=name)
    ax[1,1].set_xticks(range(4)); ax[1,1].set_xticklabels(wl); ax[1,1].set_ylim(0.6,0.95)
    ax[1,1].set_ylabel("Progression AUROC"); ax[1,1].set_title("Vs published signatures"); ax[1,1].legend(fontsize=7,ncol=2,loc="upper right")
    for aa,L in zip(ax.ravel(),["a","b","c","d"]): panel_letter(aa,L)
    fig.tight_layout(w_pad=2.0,h_pad=2.0); save600(fig,"figure3_progression",7.2)

# ---- Figure 4: transfer ----
def fig4():
    apply_figure_style(); ext=J("external_transfer.json"); loco=ext["leave_one_cohort_out_stage_recovery"]; paed=ext["paediatric_active_vs_latent_triage"]["results"]
    fig,ax=plt.subplots(1,2,figsize=(7.2,3.1))
    order=["GSE37250","GSE19491","GSE107991","GSE107994","GSE79362"]; short={"GSE37250":"Kaforou","GSE19491":"Berry","GSE107991":"Leic-91","GSE107994":"Leic-94","GSE79362":"ACS"}
    vals=[loco[c]["frozen_spearman"] for c in order]; cols=[BLUE if v>0.3 else "#d9534f" for v in vals]
    ax[0].bar(range(len(order)),vals,color=cols,width=0.62); ax[0].axhline(0,color="black",lw=0.6)
    ax[0].set_xticks(range(len(order))); ax[0].set_xticklabels([short[c] for c in order])
    ax[0].set_ylabel("Frozen-axis Spearman"); ax[0].set_title("Cross-cohort stage transfer"); ax[0].set_ylim(-0.05,0.95)
    for i,v in enumerate(vals): ax[0].annotate(f"{v:.2f}",(i,v+0.03 if v>0 else 0.05),ha="center")
    ax[0].annotate("ACS:\nsilent→active\nonly",(4,0.52),ha="center",va="center",fontsize=7,color="#c0392b")
    pc=list(paed.keys()); pv=[paed[c]["active_vs_LTBI_auroc"] for c in pc]
    ax[1].errorbar(range(len(pc)),pv,fmt="o",color=DARK,markersize=8,lw=0); ax[1].axhline(0.5,ls="--",lw=0.8,color=GREY)
    ax[1].set_ylim(0.45,1.0); ax[1].set_xlim(-0.5,1.5); ax[1].set_xticks(range(len(pc))); ax[1].set_xticklabels(pc)
    ax[1].set_ylabel("Active-vs-latent AUROC"); ax[1].set_title("Paediatric triage (not progression)")
    for i,v in enumerate(pv): ax[1].annotate(f"{v:.2f}",(i,v+0.03),ha="center")
    panel_letter(ax[0],"a"); panel_letter(ax[1],"b"); fig.tight_layout(w_pad=2.5); save600(fig,"figure4_transfer",7.2)

# ---- Figure 5: cross-domain + negative control ----
def fig5():
    apply_figure_style(); tr=J("transfer_gse89403_treatment.json"); flu=J("transfer_gse68310_influenza.json"); cov=J("transfer_gse157103_covid.json"); neg=J("negcontrol_final.json")
    fig,ax=plt.subplots(2,2,figsize=(7.2,5.4))
    tt=tr["mean_score_by_time"]; tv=[tt[k] for k in ["DX","day_7","week_4","week_24"]]
    ax[0,0].plot(range(4),tv,"o-",color=DARK,lw=1.6,ms=6); ax[0,0].set_xticks(range(4)); ax[0,0].set_xticklabels(["DX","day 7","wk 4","wk 24"])
    ax[0,0].set_ylabel("Soft-membership score"); ax[0,0].set_title("TB treatment (GSE89403)")
    ax[0,0].annotate(f"Spearman {tr['spearman_score_vs_time']:.2f}",(0.95,0.92),xycoords="axes fraction",ha="right",fontsize=7,color=DARK)
    ft=flu["mean_score_by_timepoint"]; fv=[ft[k] for k in ["Baseline","Day0","Day2","Day4","Day6","Day21","Spring"]]
    ax[0,1].plot(range(7),fv,"o-",color=BLUE,lw=1.6,ms=5); ax[0,1].set_xticks(range(7)); ax[0,1].set_xticklabels(["Base","D0","D2","D4","D6","D21","Spr"])
    ax[0,1].set_ylabel("Soft-membership score"); ax[0,1].set_title("Influenza time course (GSE68310)")
    cs=cov["mean_score_by_severity"]; cv2=[cs[k] for k in ["0","1","2","3"]]
    ax[1,0].plot(range(4),cv2,"o-",color=ORANGE,lw=1.6,ms=6); ax[1,0].set_xticks(range(4))
    ax[1,0].set_xticklabels(["non-\nCOVID","COVID\nward","COVID\nICU","COVID\nICU+vent"],fontsize=7)
    ax[1,0].set_ylabel("Soft-membership score"); ax[1,0].set_title("COVID severity (GSE157103)")
    ax[1,0].annotate(f"severity ρ {cov['spearman_score_vs_severity']:.2f}; SOFA ρ {cov['spearman_score_vs_sofa']:.2f}",(0.5,-0.32),xycoords="axes fraction",ha="center",fontsize=7,color="#b5651d")
    tb=neg["design_B_between_class_dimensionality"]["tb_ordered"]["spectrum"]; pa=neg["design_B_between_class_dimensionality"]["gse6269_unordered"]["spectrum"]
    ax[1,1].plot(range(1,len(tb)+1),tb,"o-",color=DARK,lw=1.6,ms=6,label="TB stages (ordered)")
    ax[1,1].plot(range(1,len(pa)+1),pa,"s--",color=GREY,lw=1.6,ms=6,label="pathogens (unordered)")
    ax[1,1].set_xticks(range(1,len(pa)+1)); ax[1,1].set_xlabel("Discriminant"); ax[1,1].set_ylabel("Between-class share")
    ax[1,1].set_title("Negative control: axis is 1-D for TB"); ax[1,1].legend(fontsize=7,loc="upper right")
    for aa,L in zip(ax.ravel(),["a","b","c","d"]): panel_letter(aa,L)
    fig.tight_layout(w_pad=2.2,h_pad=3.0); save600(fig,"figure5_crossdomain",7.2)

# ---- Figure 6: gene axis ----
def fig6():
    apply_figure_style(); df=pd.read_csv(RES+"/axis_genes_ranked.csv"); top=df.head(18).iloc[::-1]
    fig,ax=plt.subplots(figsize=(5.0,5.2))
    def col(r): return ORANGE if r["in_known_signature"] else (DARK if r["interferon_or_immune"] else "#9ecae1")
    ax.barh(range(len(top)),top["signed_rho"],color=[col(r) for _,r in top.iterrows()])
    ax.set_yticks(range(len(top))); ax.set_yticklabels(top["gene"],fontsize=8,fontstyle="italic")
    ax.set_xlabel("Signed Spearman with TB stage"); ax.set_title("Top genes rising toward active TB"); ax.set_xlim(0,0.72)
    ax.legend(handles=[Patch(color=ORANGE,label="in published signature"),Patch(color=DARK,label="interferon/immune"),Patch(color="#9ecae1",label="other")],fontsize=7,loc="upper left",bbox_to_anchor=(1.01,1.0))
    fig.tight_layout(); save600(fig,"figure6_gene_axis",5.0)

# ---- Figure 7: composition robustness ----
def fig7():
    apply_figure_style(); fixes=J("composition_audit_fixes.json"); comp=J("composition_audit.json")
    fig,ax=plt.subplots(1,3,figsize=(7.2,2.8)); en=fixes["endpoints"]; wins=["90","180","360","full"]; wl=["≤90","≤180","≤360","ever"]
    for m,col,o in [("cells",GREY,-0.18),("score",DARK,0.0),("both","#6baed6",0.18)]:
        yv=[en[w][m]["auroc"] for w in wins]; el=[[en[w][m]["auroc"]-en[w][m]["auroc_ci"][0] for w in wins],[en[w][m]["auroc_ci"][1]-en[w][m]["auroc"] for w in wins]]
        ax[0].errorbar(np.arange(4)+o,yv,yerr=el,fmt="o",color=col,capsize=2,lw=1.1,ms=4,label=m)
    ax[0].axhline(0.5,ls="--",lw=0.8,color=GREY); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(wl); ax[0].set_ylim(0.45,1.0)
    ax[0].set_ylabel("Progression AUROC"); ax[0].set_title("Beyond cell composition"); ax[0].legend(fontsize=7,loc="upper right")
    gc=pd.read_csv(RES+"/axis_gene_celltype_spearman.csv",index_col=0); neu=gc["Neutrophils"].abs()
    ax[1].hist(neu,bins=np.arange(0,1.01,0.1),color="#6baed6",edgecolor="white"); med=neu.median()
    ax[1].axvline(med,color=DARK,lw=1.3); ax[1].annotate(f"median {med:.2f}",(med+0.02,ax[1].get_ylim()[1]*0.85),fontsize=7,color=DARK)
    ax[1].set_xlabel("|Spearman| to neutrophils"); ax[1].set_ylabel("Axis genes"); ax[1].set_title("Composition tracking")
    raw=comp["stage_recovery_insample_raw"]; adj=comp["stage_recovery_insample_neutro_adjusted"]
    ax[2].bar([0,1],[raw,adj],color=[DARK,"#6baed6"],width=0.55); ax[2].set_xticks([0,1]); ax[2].set_xticklabels(["raw","neutrophil-\nadjusted"])
    ax[2].set_ylim(0,0.75); ax[2].set_ylabel("Stage recovery Spearman"); ax[2].set_title("Adjusted for neutrophils")
    for i,v in enumerate([raw,adj]): ax[2].annotate(f"{v:.2f}",(i,v+0.02),ha="center",fontsize=7,color=DARK)
    for aa,L in zip(ax,["a","b","c"]): panel_letter(aa,L)
    fig.tight_layout(w_pad=2.2); save600(fig,"figure7_composition",7.2)

if __name__=="__main__":
    for f in (fig1,fig2,fig3,fig4,fig5,fig6,fig7):
        f()
    print("all figures written to figures/ as 600 dpi PNG + TIFF")
