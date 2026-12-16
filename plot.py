"""Regenerate the illustration (not used by the proof)."""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

base=Path(__file__).resolve().parent
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":"#102e43",
                     "axes.labelcolor":"#425865","xtick.color":"#425865","ytick.color":"#425865"})
fig=plt.figure(figsize=(13,5.5),facecolor="#faf9f5")
cmap=LinearSegmentedColormap.from_list("tilt",["#e3eeed","#91c5ba","#358882","#274d65","#962f46","#ed8437"])
ink="#102e43"
fig.text(.037,.908,"Two chiral membrane configurations",weight="bold",fontsize=20)
fig.text(.037,.846,"300 beads per mesh    /    Face color: mean director tilt at its three vertices",fontsize=11,color="#445c69")


def norm(x):
    return np.sqrt((x*x).sum(-1,keepdims=True))


def unit(x):
    return x/norm(x)


def draw(kind,box,title):
    ax=fig.add_axes(box)
    m=json.loads((base/(kind+'.json')).read_text())
    data=np.array(m['sites'])
    F=np.array(m['faces'])
    directors=unit(np.array(m['directors'],float))
    if kind=='disk':
        i,j=data.T
        X=np.c_[i+j*.5,j*np.sqrt(.75),j*0]
        Y=X.copy()
    else:
        r,j,z=data.T
        X=np.c_[r*np.cos(j*np.pi/20),r*np.sin(j*np.pi/20),z]*1e-9
        a=.32
        Y=np.c_[X[:,0],np.sin(a)*X[:,1]+np.cos(a)*X[:,2],-np.cos(a)*X[:,1]+np.sin(a)*X[:,2]]
    normal=np.zeros_like(X)
    for i,j,k in (np.roll(F,s,axis=1).T for s in range(3)):
        u,v=X[j]-X[i],X[k]-X[i]
        angle=np.arccos((unit(u)*unit(v)).sum(axis=1))
        np.add.at(normal,i,angle[:,None]*unit(np.cross(u,v)))
    tilt=np.arccos(np.clip(abs((unit(normal)*directors).sum(1)),0,1))*180/np.pi
    F=F[Y[F,2].mean(1).argsort()]
    ax.add_collection(PolyCollection(Y[F,:2],facecolors=cmap(tilt[F].mean(1)/90),
                                    edgecolors="#496871",linewidths=.40))
    if kind=='disk':
        ax.add_patch(plt.Polygon([(0,0),(1,0),(.5,np.sqrt(.75))],ec=ink,fc='white',lw=1))
    ax.set_aspect("equal")
    ax.autoscale()
    ax.margins(.02)
    ax.axis('off')
    fig.text(box[0]+box[2]/2,.746,title,fontsize=12,ha='center',weight="bold")


draw('disk',[.028,.179,.273,.516],"Disk   /   plan view")
draw('cat',[.301,.179,.261,.516],"Catenoid   /   oblique view")
ax=fig.add_axes([.091,.105,.414,.017])
cb=fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0,90),cmap=cmap),cax=ax,
                orientation='horizontal',ticks=[0,30,60,90])
cb.outline.set_visible(False)
cb.ax.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter('%d°'))
cb.ax.tick_params(length=0)
ax=fig.add_axes([.647,.218,.314,.49],facecolor='none')
fig.text(.804,.746,"Fixed mesh and director energies",fontsize=12,weight='bold',ha='center')
ax.spines[['top','right','left']].set_visible(False)
ax.spines['bottom'].set_color('#91a4ac')
ax.tick_params(length=0,pad=6)
ax.grid(axis='y',color='#d3dada',lw=.85)
ax.set(xlim=(.7,1.2),ylim=(-3240,-2850),xlabel="Chiral coupling  $k_c$",ylabel="Energy  ($k_B T$)")
ax.set_yticks([-3200,-3100,-3000,-2900])
x=np.linspace(.7,1.2)
for name,col,g,h,dy in [('Disk','#aa4e26',-2956.139321,-93.428815,18),
                        ('Catenoid','#0b716c',-2365.687843,-719.226346,92)]:
    ax.plot(x,g+h*x,color=col,linewidth=2.6)
    ax.text(1.20,g+h*1.20+dy,name,color=col,ha='right',weight='bold')
a=.94351838878
b=-2956.139321-93.428815*a
ax.plot([a,a],[-3240,b],color=ink,ls='--',lw=1)
ax.scatter([a],[b],s=45,facecolors=ink,edgecolors='white',zorder=4)
ax.annotate("Pair tie at 0.94352",(a,b),xytext=(.973,-2935),arrowprops=dict(arrowstyle='-',color=ink),fontsize=10)
fig.text(.804,.06,"These lines do not give the sector minima.",fontsize=10,color="#445c69",ha='center')
fig.savefig(base/'meshes.png',dpi=165)
