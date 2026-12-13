import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle, Polygon
import csv, pathlib, math
OUT=pathlib.Path.home()/"workspace/carotenoid-brown-fucoxanthin/manuscript/submission_jphycology_2026-12-13/figures"
OUT.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.linewidth":0.8})
C={"brown":"#8c5a2b","diatom":"#3a7ca5","non":"#888888","hyd":"#c9a227","accent":"#b03a2e","light":"#f2ede4","green":"#4a7c59"}
def save(fig,name):
    fig.savefig(OUT/f"{name}.png",dpi=300,bbox_inches="tight")
    fig.savefig(OUT/f"{name}.pdf",bbox_inches="tight")
    plt.close(fig); print(name)
def box(ax,x,y,w,h,text,fc="white",ec="#333333",fs=9,bold=False,tc="black"):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.02,rounding_size=0.03",fc=fc,ec=ec,lw=1.2))
    ax.text(x+w/2,y+h/2,text,ha="center",va="center",fontsize=fs,weight="bold" if bold else "normal",color=tc)
def arrow(ax,x1,y1,x2,y2,color="#333333",style="-",lw=1.6):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=14,color=color,lw=lw,linestyle=style,shrinkA=2,shrinkB=2))

# Fig1
fig,ax=plt.subplots(figsize=(10,5.2)); ax.set_xlim(0,10); ax.set_ylim(0,5.2); ax.axis("off")
ax.text(0.1,5.0,"A  Brown algal route (proposed main pathway)",fontsize=11,weight="bold")
names=["Zeaxanthin","Violaxanthin","Neoxanthin","Fucoxanthinol","Fucoxanthin"]
xs=[0.2,2.15,4.1,6.35,8.35]
for i,(x,n) in enumerate(zip(xs,names)):
    fc="#fdecea" if i in (2,3) else "white"
    box(ax,x,3.55,1.45,0.62,n,fc=fc,ec=C["accent"] if i in (2,3) else "#333333",fs=9,bold=i>=2)
for i in range(4): arrow(ax,xs[i]+1.45,3.86,xs[i+1],3.86,color=C["accent"] if i==2 else "#333333",lw=2.2 if i==2 else 1.5)
ax.text(1.75,4.32,"ZEP / VDE\n(shared upstream)",ha="center",fontsize=8)
ax.text(5.72,4.45,"UNRESOLVED\noxidative step\nnet +O",ha="center",fontsize=8.5,weight="bold",color=C["accent"])
ax.text(5.72,2.98,"candidate proteins\nOG0010211 (1st)\nOG0012461 (2nd)\nOG0012280 (3rd)",ha="center",fontsize=8,
        bbox=dict(boxstyle="round,pad=0.3",fc="#fff8e6",ec=C["accent"]))
ax.text(7.92,4.32,"XACT\nacetylation",ha="center",fontsize=8)
ax.text(7.92,3.30,"Cao et al. 2026",ha="center",fontsize=7.5,style="italic")
ax.text(0.1,2.55,"B  Diatom-type downstream route (contrast)",fontsize=11,weight="bold")
box(ax,4.1,1.75,1.45,0.55,"Neoxanthin",fs=9)
arrow(ax,5.55,2.02,6.35,2.02,color="#999999",style="--")
box(ax,6.35,1.75,3.45,0.55,"VDL2  →  ZEP1  →  CRTISO5  →  fucoxanthin",fc="#eeeeee",ec="#999999",fs=8.5,tc="#555555")
ax.text(8.07,1.48,"no detectable homologs in the six brown algae examined",ha="center",fontsize=8,color="#555555",style="italic")
ax.text(0.1,1.08,"C  Mechanistic hypotheses for the unresolved step (all hypotheses; keto-oxygen origin unmeasured)",fontsize=10,weight="bold")
hyps=[("A","epoxidation +\nMeinwald-type\nrearrangement"),("B","vinylic hydroxylation\n+ enol–keto\ntautomerization"),("C","hydration + alcohol\noxidation\n(keto O from water)"),("D","prior\nisomerization")]
for i,(h,t) in enumerate(hyps):
    x=0.25+i*2.45
    box(ax,x,0.08,2.2,0.78,f"{h}: {t}",fc=C["light"],fs=8)
save(fig,"fig2_pathway")

# Fig2
fig,(ax,ax2)=plt.subplots(1,2,figsize=(10,5.4),gridspec_kw={"width_ratios":[1.25,1]})
ax.set_xlim(0,10); ax.set_ylim(0,10); ax.axis("off"); ax.set_title("A  Comparative layers (17 primary genomes)",loc="left",weight="bold",fontsize=11)
groups=[("Brown algae — intersection (6)",C["brown"],["Ectocarpus siliculosus","Ectocarpus sp.","Saccharina japonica","Saccharina sculpera","Sargassum hemiphyllum","Undaria pinnatifida"]),
("Diatom-type producers (8)",C["diatom"],["Phaeodactylum tricornutum","Thalassiosira pseudonana","Fistulifera solaris","Skeletonema marinoi","Pseudo-nitzschia pungens","Isochrysis galbana","Prymnesium parvum","Pelagomonas calceolata"]),
("Non-producer controls (2)",C["non"],["Microchloropsis gaditana","Nannochloropsis oceanica"]),
("Unassigned (1)",C["hyd"],["Hydrurus foetidus*"])]
y=9.3
for title,col,sps in groups:
    ax.text(0.2,y,title,fontsize=9,weight="bold",color=col); y-=0.42
    for sp in sps:
        ax.plot([0.45,0.85],[y+0.12,y+0.12],color=col,lw=1.4)
        ax.text(0.95,y,sp,fontsize=8,style="italic"); y-=0.36
    y-=0.18
ax.text(0.2,0.25,"+ 13 additional genomes for 30-genome testing (Fig. 4),\n incl. Schizocladia ischiensis — sister to brown algae,\n not an independent replicate.\n*Production inferred at class level only.",fontsize=7.5,color="#444444")
ax2.set_xlim(0,10); ax2.set_ylim(0,10); ax2.axis("off"); ax2.set_title("B  Expected distribution (design)",loc="left",weight="bold",fontsize=11)
ax2.add_patch(Circle((3.8,5.6),3.0,fc=C["diatom"],alpha=0.35,ec=C["diatom"],lw=2))
ax2.add_patch(Circle((6.2,5.6),3.0,fc=C["brown"],alpha=0.35,ec=C["brown"],lw=2))
ax2.text(2.2,7.6,"A: fucoxanthin\nproducers\n14 species",ha="center",fontsize=8.5,weight="bold")
ax2.text(7.8,7.6,"B: no diatom-type\ndownstream\n7 species",ha="center",fontsize=8.5,weight="bold")
ax2.text(2.3,4.6,"A only: 8\ndiatom-type\nroute",ha="center",fontsize=8.5)
ax2.text(5.0,5.4,"6\nbrown\nalgae",ha="center",fontsize=10,weight="bold")
ax2.text(7.9,4.6,"B only: 1\nHydrurus",ha="center",fontsize=8.5,style="italic")
ax2.text(5.0,1.55,"Outside both circles: 2 non-producer\neustigmatophyte controls",ha="center",fontsize=8.5,
         bbox=dict(boxstyle="round,pad=0.3",fc="#eeeeee",ec="#888888"))
ax2.text(5.0,0.35,"Strict candidates 1,724 OG  •  with Hydrurus 72 OG  •  oxidoreductase domain 7 OG",ha="center",fontsize=7.8,weight="bold")
save(fig,"fig1_species_design")

# Fig3 funnel
def funnel(ax,title,items,color):
    ax.set_xlim(0,10); ax.set_ylim(0,len(items)); ax.axis("off"); ax.set_title(title,loc="left",weight="bold",fontsize=11)
    maxv=math.log10(items[0][1])
    for i,(label,val,note) in enumerate(items):
        y=len(items)-1-i
        num=val if isinstance(val,int) else 16
        w=3.4+5.4*(math.log10(max(num,1))/maxv)
        x=(10-w)/2
        ax.add_patch(FancyBboxPatch((x,y+0.08),w,0.78,boxstyle="round,pad=0.02,rounding_size=0.08",fc=color,ec="white",alpha=0.55+0.45*i/max(len(items)-1,1)))
        ax.text(5,y+0.47,f"{label}: {val:,}" if isinstance(val,int) else f"{label}: {val}",ha="center",va="center",fontsize=8,weight="bold",color="white" if i>1 else "black")
        if note: ax.text(5,y-0.02,note,ha="center",va="top",fontsize=7.2,color="#444444")
fig,(a1,a2)=plt.subplots(1,2,figsize=(10,5.6))
funnel(a1,"A  Overall screening funnel",[
 ("Input proteins",218737,"17 genomes"),("Orthogroups",27514,""),("Strict distribution",1724,"6/6 brown, 0/8 diatom-type, 0/2 non-producer"),
 ("Oxidoreductase domain",7,"initial seven-family panel"),("Ranked candidates",3,"OG0010211 > OG0012461 > OG0012280")],C["diatom"])
funnel(a2,"B  Background funnel (quantified)",[
 ("Background OG",2948,"≥5/6 brown, 0/8, 0/2"),("Oxidoreductase domain","16 (0.54%)","of defined background set"),
 ("Low copy number",13,""),("Plausible length",11,"after uniform locus re-prediction"),("Domain completeness",8,""),
 ("Catalytic motif",6,""),("Clean absence",1,"OG0010211 alone")],C["brown"])
fig.text(0.5,0.01,"OG0012461 (2nd) and excluded OG0010111 / OG0012791 rose during uniform re-prediction.  Schizocladia in 580/1,724 strict OG (33.6%) — not an independent replicate.\nAbsence = no detectable homolog under stated criteria, bounded by detection limits.",ha="center",fontsize=7.8,color="#444444")
fig.tight_layout(rect=[0,0.07,1,1])
save(fig,"fig3_funnel")

# Fig4
fig=plt.figure(figsize=(10,5.8)); gs=fig.add_gridspec(2,2,width_ratios=[1.5,1],height_ratios=[1.35,1])
ax=fig.add_subplot(gs[0,:]); ax.set_xlim(0,560); ax.set_ylim(0,3.6); ax.axis("off")
ax.set_title("A  Candidate models and domains (schematic, to scale)",loc="left",weight="bold",fontsize=11)
rows=[(2.7,"1  OG0010211  PF01494 flavin monooxygenase-like","364–408 aa lower-bound models; GxGxxG 6/6; Schizocladia 489 aa",408,C["accent"],[(20,390,"PF01494")]),
(1.55,"2  OG0012461  PF00487 FAD2-like (fatty acid desaturase 2-like)","496–507 aa; histidine boxes retained; membrane enzyme",507,C["brown"],[(30,480,"PF00487")]),
(0.4,"3  OG0012280  PF03171 2OG-Fe(II) dioxygenase-like","463–480 aa; Fe-binding triad + RxS",480,C["diatom"],[(120,460,"PF03171")])]
for y,title,note,length,col,doms in rows:
    ax.text(0,y+0.62,title,fontsize=9,weight="bold",color=col)
    ax.add_patch(Rectangle((0,y),length,0.42,fc="#eeeeee",ec="#666666"))
    for s,e,lab in doms:
        ax.add_patch(Rectangle((s,y),e-s,0.42,fc=col,alpha=0.75,ec="none"))
        ax.text((s+e)/2,y+0.21,lab,ha="center",va="center",fontsize=8,color="white",weight="bold")
    ax.text(length+12,y+0.21,note,fontsize=8,va="center")
ax.set_xlabel("amino acids")
ax2=fig.add_subplot(gs[1,0])
labels=["OG0010211\n(1st)","OG0012461\n(2nd)","OG0012280\n(3rd)","HpxO\nreference","Neoxanthin\n(substrate)"]
vals=[399,218.6,100.4,418,626]; cols=[C["accent"],C["brown"],C["diatom"],"#999999","#dddddd"]
bars=ax2.bar(labels,vals,color=cols,edgecolor="#555555")
for b,v in zip(bars,vals): ax2.text(b.get_x()+b.get_width()/2,v+14,f"{v:g}",ha="center",fontsize=8.5,weight="bold")
ax2.set_ylabel("cavity / molecular volume (Å³)"); ax2.set_ylim(0,720)
ax2.set_title("B  Predicted cavity volumes (descriptive only)",loc="left",weight="bold",fontsize=10)
ax2.tick_params(labelsize=8)
ax3=fig.add_subplot(gs[1,1]); ax3.axis("off")
ax3.text(0,0.95,"Interpretation",fontsize=10,weight="bold",va="top")
ax3.text(0,0.82,"• Substrate acceptance by the C40\n  substrate is unproven for all three.\n• No docking was performed.\n• OG0012461 modeled without a\n  bilayer; not directly comparable\n  with soluble candidates.\n• Whether neoxanthin can enter the\n  OG0010211 pocket remains to be\n  verified in future work.",fontsize=8.8,va="top",
  bbox=dict(boxstyle="round,pad=0.4",fc="#fff8e6",ec=C["accent"]))
fig.tight_layout(); save(fig,"fig5_candidates")

# Fig5
rows=list(csv.DictReader(open(pathlib.Path.home()/"workspace/carotenoid-brown-fucoxanthin/manuscript/table3_distribution_30genomes.csv")))
assert len(rows)==30, len(rows)
from collections import Counter
for k in ["OG0010211_verdict","OG0012461_verdict","OG0012280_verdict"]:
    print(k,Counter(r[k] for r in rows))
fig,ax=plt.subplots(figsize=(8.5,9))
verdicts=["OG0010211_verdict","OG0012461_verdict","OG0012280_verdict"]
heads=["OG0010211\n1st: 7/5/18","OG0012461\n2nd: 6/2/22","OG0012280\n3rd: 6/0/24"]
colmap={"present":C["green"],"weak":"#e6c65c","undetected":"#eeeeee"}
sym={"present":"●","weak":"◐","undetected":"○"}
layercol={}
for i,r in enumerate(rows):
    y=len(rows)-1-i
    lay=r["layer"]
    lc=C["brown"] if "Brown" in lay or "Schizo" in lay else C["diatom"] if "diatom-type" in lay else C["non"] if "non-producer" in lay else C["hyd"]
    ax.add_patch(Rectangle((-0.55,y-0.42),0.18,0.84,fc=lc,ec="none"))
    label=r["species"]+(" †" if r["species"]=="Skeletonema costatum" else "")
    ax.text(-0.28,y,label,ha="left",va="center",fontsize=8.5,style="italic")
    for j,k in enumerate(verdicts):
        v=r[k]
        ax.add_patch(Rectangle((3.1+j*1.15,y-0.42),1.05,0.84,fc=colmap[v],ec="white"))
        ax.text(3.62+j*1.15,y,sym[v],ha="center",va="center",fontsize=11,color="white" if v=="present" else "#555555")
    ax.text(6.75,y,lay,fontsize=7,color="#555555",va="center")
for j,h in enumerate(heads): ax.text(3.62+j*1.15,len(rows)+0.35,h,ha="center",va="bottom",fontsize=7.2,weight="bold")
ax.set_xlim(-0.6,10.2); ax.set_ylim(-1.6,len(rows)+1.8); ax.axis("off")
ax.set_title("Distribution across 30 genomes  (present / weak / no detectable homolog)",loc="left",weight="bold",fontsize=11,pad=28)
ax.text(-0.55,-1.45,"● present (identity ≥0.30, coverage ≥0.50)   ◐ weak   ○ no detectable homolog\n† Skeletonema costatum: fragment only; scored undetected for OG0010211.\nPositive controls XACT/ZEP2/VDE: 27/27 species × gene combinations. Detection: 70% at ~40% identity, 47% at 35%, 3% at 30%.",fontsize=7.8,color="#444444",va="top")
save(fig,"fig4_distribution30")
print("done")
