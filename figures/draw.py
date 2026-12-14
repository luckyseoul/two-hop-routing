"""Run with Python and matplotlib. The planner itself has no dependencies."""
import csv
from fractions import Fraction
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
root=Path(__file__).resolve().parent
navy='#10243b'
teal='#50e2c1'
gold='#ffc16d'
light='#ccdaeb'
def panel(height):
    global fig,ax
    fig=plt.figure(figsize=(12,height/100),facecolor=navy)
    ax=fig.add_axes([0,0,1,1],xlim=(0,1200),ylim=(height,0))
    ax.axis('off')
def label(x,y,s,c='white',sz=16,b=False,align='left'):
    ax.text(x,y,s,color=c,fontsize=sz,weight='bold' if b else 'normal',ha=align,va='center')
def save(name):
    fig.savefig(root/(name+'.png'),dpi=160)
    plt.close(fig)
panel(365)
label(45,48,'How a relay frees up a busy link',sz=23,b=True)
label(45,94,'Example   /   A needs to send 1.2 units to B. The direct link carries 1.0.',light)
for a,b,c in [((155,279),(1045,279),gold),((150,264),(566,167),teal),((634,167),(1050,264),teal)]:
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',color=c,lw=3,mutation_scale=23))
for x,y,s in [(110,279,'A'),(600,158,'R'),(1090,279,'B')]:
    ax.add_patch(Circle((x,y),32,fc='#203e59',ec=light,lw=2))
    label(x,y,s,sz=18,b=True,align='center')
for x,s in [(298,'Stage 0.2'),(902,'Forward 0.2')]:
    label(x,175,s,teal,16,True,'center')
label(600,241,'Direct  1.0',gold,17,True,'center')
label(600,330,'R stores the extra 0.2 units and forwards them in the next cycle.',light,15,False,'center')
save('relay')
with (root.parent/'replay.csv').open() as f: rows=list(csv.DictReader(f))
panel(440)
label(45,48,'Share of requested traffic served',sz=23,b=True)
for x,c,s in [(50,gold,'Optimal direct-only'),(435,teal,'Two-hop planner')]:
    ax.scatter(x+5,100,s=120,color=c)
    label(x+25,100,s,light)
for i,name in enumerate(['Abilene','GEANT']):
    data=[r for r in rows if r['dataset']==name]
    y=174+120*i
    label(45,y,['Abilene','GÉANT'][i],sz=18,b=True)
    label(45,y+35,f'{len(data)} snapshots',light,14)
    for j,(key,c) in enumerate([('best_direct',gold),('planned',teal)]):
        mean=float(sum(Fraction(r[key]) for r in data)/len(data))
        v=y+38*j
        ax.barh(v,740,left=255,height=24,color='#294058')
        ax.barh(v,740*mean,left=255,height=24,color=c)
        label(1018,v,f'{mean:.2%}',c,16,True)
label(45,401,'Offline simulation   /   Same slot budget per comparison. Each snapshot planned separately.',light,14)
save('replay')
