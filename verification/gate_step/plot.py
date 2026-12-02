"""Plot the demonstration. Usage: python plot.py jump.json"""
import csv
import json
import sys
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt

with open(sys.argv[1]) as src:
    D = json.load(src)
for key in ['base', 'sweep']:
    with open(key+'.csv', 'w', newline='') as dst:
        out = csv.DictWriter(dst, list(D[key][0]))
        out.writeheader()
        out.writerows(D[key])

b = sorted(D['base'], key=lambda r: r['n'])
N = [r['n'] for r in b]

def v(k):
    return np.asarray([r[k] for r in b],float)

plt.rcParams.update({'font.size':10, 'pdf.fonttype':42, 'svg.fonttype':'none',
                     'axes.spines.right':False, 'axes.spines.top':False})
f,g = plt.subplots(2,3,figsize=(14,8),layout='constrained')
a,c,d,e,h,i = g.ravel()
f.suptitle('Instantaneous electrostatic response to an 80 mV gate step  |  Frozen mobile charge',
           fontsize=15,weight='bold')
im = a.pcolormesh(np.linspace(0,60,193),np.linspace(0,24,193),D['map'],
                  cmap='viridis',vmin=0,vmax=80,shading='flat',rasterized=True)
a.axhline(12,ls='--',color='white',lw=1)
a.plot([0,60],[24,24],color='#bd4d21',lw=4,clip_on=False)
for x in (0,60):
    a.plot([x,x],[0,12],color='#333333',lw=4,clip_on=False)
a.set(xlabel='Source to drain, x (nm)',ylabel='Height, z (nm)',yticks=[0,12,24],
      xlim=(0,60),ylim=(0,24))
f.colorbar(im,ax=a,label='Δφ (mV)')
c.semilogx(N,v('qG'),'o-',ms=4,label='Gate')
c.semilogx(N,-v('qS')-v('qD'),'x--',ms=5,label='−(source + drain)')
c.set(xlabel='Cells per axis',ylabel='Electrode charge change (pC/m)')
c.legend(frameon=False)
for j,t in enumerate(['Upper 1.5 nm','Upper 3 nm','Upper 6 nm'],1):
    d.semilogx(N,100*v('F'+str(j)),'o-',ms=3,label=t)
d.set(xlabel='Cells per axis',ylabel='Share of drain charge (%)',ylim=(0,85))
d.legend(frameon=False,fontsize=9,loc='lower right')
params = ['L','tf','tb','ef','eb']
baseline = dict(zip(params,[60,12,12,30,70]))
for ax,key,lab in zip([e,h,i],['L','tb','ef'],
    ['Channel length (nm)','Electrolyte thickness (nm)','Film relative permittivity']):
    rows = {}
    for r in sorted(D['sweep'],key=lambda r:r['n']):
        if all(r[p]==baseline[p] for p in params if p!=key):
            rows[r[key]]=r
    x = sorted(rows)
    ref = rows[baseline[key]]
    for metric,name,marker in [('qG','Gate charge','o'),('vF','Mean film voltage','s')]:
        ax.plot(x,[rows[z][metric]/ref[metric] for z in x],marker+'-',label=name)
    ax.set(xlabel=lab,ylabel='Ratio to baseline',xticks=x,ylim=(0.45,1.48))
    ax.axhline(1,color='gray',ls=':',lw=1)
e.legend(frameon=False,fontsize=9,loc='lower right')
titles=['A   Voltage jump · gate at top','B   Electrode charge balance',
        'C   Localization near interface','D   Channel length',
        'E   Electrolyte thickness','F   Film permittivity']
for ax,t in zip(g.ravel(),titles):
    ax.set_title(t,loc='left',weight='bold',fontsize=11,pad=10)
    if ax is not a:
        ax.grid(alpha=.18)
for ext in ['svg','png','pdf']:
    f.savefig('F_step.'+ext,dpi=240)
