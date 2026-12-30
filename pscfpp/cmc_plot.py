"""Render the CMC and shape diagrams from the CSVs (no solver needed)."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

INK="#122d47"
S,C,L="#007d74","#cc5218","#6550a5"
COLORS={"S":S,"C":C,"L":L}
NAME={"S":"Sphere","C":"Cylinder","L":"Lamella"}
plt.rcParams.update({"font.size":10,"axes.spines.right":False,"axes.spines.top":False,
    "axes.edgecolor":"#abc0d1","axes.labelcolor":INK,"text.color":INK,"axes.titlecolor":INK,
    "xtick.color":INK,"ytick.color":INK,"axes.titleweight":"bold","legend.frameon":False,
    "axes.axisbelow":True,"grid.color":"#e2eaf1","axes.formatter.useoffset":False})


def table(folder,name):
    return np.genfromtxt(folder/(name+".csv"),delimiter=",",names=True,dtype=None,encoding="utf8")


def title(fig,text,sub):
    fig.text(.045,.933,text,weight="bold",size=18)
    fig.text(.045,.88,sub,color="#405c74",size=11)


def panel(ax,text):
    ax.set_title(text,loc="left",pad=10)
    ax.grid()


def convergence(data):
    roots=table(data,"roots")
    steps=table(data,"steps")
    d=table(data,"limits")
    d=d[(d["g"]=="S") & (d["ds_fine"]==.000625)]
    r=roots[(roots["g"]=="S") & (roots["tol"]==1e-8)]
    fig,axes=plt.subplots(2,2,figsize=(11.4,7.9))
    fig.subplots_adjust(top=.785,left=.09,right=.97,bottom=.085,wspace=.29,hspace=.55)
    title(fig,"Finding the spherical micelle threshold",
          r"AB / B   ·   $f_A=0.125$   ·   $\chi N=88.5$   ·   Concentration is the homogeneous reservoir volume fraction")
    ax=axes[0,0]
    panel(ax,"A    Bracketing zero excess grand potential")
    x=steps[steps["id"]=="S_R4_h0.005_s0.000625_e1e-08"]
    k=x[-1]
    x=np.sort(x,order="bulk")
    ax.axhline(0,lw=1,color=INK)
    ax.plot(100*x["bulk"],x["omega"],"o-",color=S,lw=2)
    ax.scatter(100*k["bulk"],k["omega"],s=82,ec=C,fc="white",zorder=5,lw=2)
    ax.annotate(f'{100*k["bulk"]:.6f}%',(100*k["bulk"],0),xytext=(.473,3.1),
                arrowprops=dict(arrowstyle="->",color=INK))
    ax.set(xlabel="Reservoir AB (vol%)",ylabel=r"$\Delta\Omega/k_BT$")
    ax=axes[0,1]
    panel(ax,"B    Contour refinement at R = 4")
    for h,color in zip((.02,.01,.005),(L,C,S)):
        y=r[(r["R"]==4)&(r["dr"]==h)&(r["ds"]<=.0025)]
        y=np.sort(y,order="ds")
        ax.plot((y["ds"]*1000)**2,100*y["bulk"],"o-",label=f"h = {h}",color=color)
    ax.set(xlabel=r"Squared contour step  $(10^3 ds)^2$",ylabel="Threshold (vol%)")
    ax.legend()
    ax=axes[1,0]
    panel(ax,"C    Spatial refinement after contour extrapolation")
    z=np.sort(d[d["R"]==4],order="dr_fine")
    xx=(100*z["dr_fine"])**2
    ax.plot(xx,100*z["contour_limit"],"o-",color=S)
    limit=100*float(z["both_limit"][0])
    ax.plot([0,xx[0]],[limit,100*z["contour_limit"][0]],"--",color=C)
    ax.scatter([0],[limit],color=C,s=34)
    ax.annotate(f"{limit:.6f}%",(0,limit),xytext=(1.15,limit-.00014),
                arrowprops=dict(arrowstyle="->",color=INK))
    ax.set(xlabel=r"Squared radial spacing  $(100h)^2$",ylabel="Threshold (vol%)")
    ax=axes[1,1]
    panel(ax,"D    Domain size at h = 0.01")
    for ds,color in [(.00125,L),(.000625,C)]:
        y=np.sort(r[(r["dr"]==.01)&(r["ds"]==ds)],order="R")
        ax.plot(y["R"],100*y["bulk"],"o-",color=color,label=f"ds = {ds}")
    y=d[d["dr_fine"]==.01]
    ax.plot(y["R"],100*y["contour_limit"],"o-",color=S,label="Contour limit")
    ax.set(xlabel="Outer radius R",xticks=[3,4,5,6],ylabel="Threshold (vol%)")
    ax.legend()
    return fig


def phase_map(data):
    p=table(data,"phases")
    b=table(data,"boundaries")
    fig,(ax,right)=plt.subplots(1,2,figsize=(12.8,5.6),gridspec_kw={"width_ratios":[1.28,1]})
    fig.subplots_adjust(top=.76,left=.072,right=.974,bottom=.2,wspace=.25)
    title(fig,"Shape selection in reflecting cells",
          r"AB / B   ·   $\chi N=88.5$   ·   Each radius optimized separately   ·   Lines connect estimated single-cell crossings")
    panel(ax,"A    Lowest free-energy density")
    for g in "SCL":
        a=p[p["winner2"]==g]
        ax.scatter(a["f"],a["c"],s=86,color=COLORS[g],label=NAME[g],marker={"S":"o","C":"s","L":"D"}[g])
    a=p[p["above_hull"]>0]
    ax.scatter(a["f"],a["c"],s=165,facecolors="none",ec=INK,lw=1.05,label="Above hull")
    for pair in ("SC","CL"):
        x=b[b["pair"]==pair]
        ax.plot(x["refined2"],x["c"],":",color=INK,lw=1.4,zorder=0)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.19),ncol=4,columnspacing=.85,handletextpad=.2)
    ax.set(xlim=(.102,.548),ylim=(.19,1.01),xlabel=r"A fraction in AB  $f_A$",
           ylabel=r"Mean AB fraction  $\bar\phi$",yticks=np.unique(p["c"]))
    panel(right,"B    At 70% AB, relative to the cylinder")
    a=p[p["c"]==.7]
    for g in "SCL":
        right.plot(a["f"],a[g]-a["C"],"o-",color=COLORS[g],label=NAME[g],ms=4,lw=2)
    for t in b[b["c"]==.7]:
        x=t["refined2"]
        right.axvline(x,color=INK,lw=1,ls=":")
        right.text(x+.006,-.205,f'{x:.3f}',fontsize=10)
    right.set(xlabel=r"A fraction in AB  $f_A$",ylabel=r"$(F_g-F_C)\,v/(Vk_BT)$",ylim=(-.25,.655))
    return fig


def hull(data):
    p=table(data,"phases")
    t=table(data,"trials")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.8,5.3))
    fig.subplots_adjust(top=.735,bottom=.16,left=.08,right=.97,wspace=.26)
    title(fig,"Two checks on stability",
          r"Left: size optimization for one branch.    Right: test a mixture at the same total composition.")
    panel(ax,r"A    Cylinder, $f_A=0.30$, 70% AB")
    for m,color in [(1,L),(2,S)]:
        q=t[(t["g"]=="C")&(t["f"]==.3)&(t["c"]==.7)&(t["m"]==m)]
        q=np.sort(q,order="R")
        ax.plot(q["R"],q["F"],"o-",color=color,label=f"Level {m}")
        pick=q[q["best"]==1]
        ax.scatter(pick["R"],pick["F"],s=130,ec=color,fc="none",lw=1.5)
    ax.set(xlabel="Cell radius R",ylabel=r"$Fv/(Vk_BT)$")
    ax.legend()
    panel(bx,r"B    Discrete convexity test, $f_A=0.425$")
    q=p[p["f"]==.425]
    f85=q["F"][q["c"]==.85][0]
    y=1000*(q["F"]+1-(f85+1)*q["c"]/.85)
    bx.axhline(0,lw=1,color=INK,ls="--")
    bx.plot(np.r_[0,q["c"][:-1]],np.r_[0,y[:-1]],"o-",color=L,lw=2)
    bx.text(.42,.13,"Pure B + 85% AB",ha="center")
    bx.annotate(f"{y[3]:.3f}",(.7,y[3]),xytext=(.48,y[3]),
                arrowprops=dict(arrowstyle="->",color=INK))
    bx.set(xlabel="Mean AB fraction",ylabel=r"$10^3$ × excess above chord",ylim=(-.25,2.5))
    return fig


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=Path(__file__).resolve().parents[1]/"data/cmc")
    ap.add_argument("--out",type=Path,default=Path("output/cmc-report"))
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for draw in (convergence,phase_map,hull):
        fig=draw(args.data)
        fig.savefig(args.out/(draw.__name__+".png"),dpi=180)
        plt.close(fig)
