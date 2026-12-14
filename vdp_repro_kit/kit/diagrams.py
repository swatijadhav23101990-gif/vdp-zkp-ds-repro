"""Fig. 1 (architecture). Figs 2 and 3 (message sequence, sampler structure) are not regenerated here; they remain image files in the manuscript."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams['font.family']='DejaVu Sans'
W,H=12.81,6.36
fig=plt.figure(figsize=(W,H),dpi=200); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(0,H); ax.axis('off')
def box(x,y,w,h,fc,ec,lw=2,r=0.12):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f"round,pad=0,rounding_size={r}",fc=fc,ec=ec,lw=lw))
zones=[('1  ANCHORING ZONE','#e9f0e6',['Custodian:\nrecords $x_i$, bound $x_{max}$','Range-checked commitments\n$C_i$ = Ped($x_i$, $r_i$)','DataAnchor:\n$C_{agg}$, $N$, $x_{max}$, $ε_{total}$']),
       ('2  PROVING ZONE','#fff5e0',['Aggregator:\n$y$ = Σ $x_i$','Secret $s_p$ committed\nbefore beacon β','Noise η from H($s_p$, β, qid);\nGroth16 proof']),
       ('3  VERIFICATION ZONE','#efe9f6',['VerifiableDP: public inputs\nfrom contract storage','Groth16 verification\n(constant-size proof)','Record $y_{pub}$, charge budget,\nbond rules'])]
zx=[0.62,4.62,8.62]; zw=4.0-0.0
for (t,fc,items),x in zip(zones,zx):
    box(x,1.75,3.6,4.3,fc,'#aaaaaa',2,0.15)
    ax.text(x+1.8,5.72,t,ha='center',va='center',fontsize=13,fontweight='bold')
    for i,s in enumerate(items):
        y=4.35-i*1.2
        box(x+0.3,y-0.1,3.0,0.95,'#e6eefb','#2b5aa0',2,0.1)
        ax.text(x+1.8,y+0.375,s,ha='center',va='center',fontsize=10.2,linespacing=1.25)
for x in zx:
    ax.annotate('',xy=(x+1.8,1.15),xytext=(x+1.8,1.75),arrowprops=dict(arrowstyle='-|>',color='#333',lw=1.5))
box(0.62,0.1,11.6,1.0,'#fce8da','#c8601a',2,0.1)
ax.text(6.42,0.6,'BLOCKCHAIN (ON-CHAIN):  $C_{agg}$ · query registration and budget ledger · beacon β · proof π · released $y_{pub}$ · bond',ha='center',va='center',fontsize=10.5)
# inter-zone arrows (placed in the gaps between zones, labels above the lines)
ax.annotate('',xy=(4.62,4.82),xytext=(4.22,4.82),arrowprops=dict(arrowstyle='-|>',color='#333',lw=1.5))
ax.text(4.42,5.0,'$C_{agg}$',ha='center',va='bottom',fontsize=9)
ax.annotate('',xy=(8.62,2.42),xytext=(8.22,2.42),arrowprops=dict(arrowstyle='-|>',color='#333',lw=1.5))
ax.text(8.42,2.6,'π, $y_{pub}$',ha='center',va='bottom',fontsize=9)
import os; fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)),'figures','fig1_architecture.png'),dpi=200)
