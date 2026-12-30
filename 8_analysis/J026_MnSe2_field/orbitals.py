from pathlib import Path
import os,csv,hashlib,numpy as np
os.chdir(Path(__file__).resolve().parent)
O=R=Path('data')
for root in [O]:
 for row in (root/'SHA256SUMS').read_text().splitlines():
    h,name=row.split()
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=h: raise ValueError(name)
ref=np.loadtxt(O/'profiles.csv',delimiter=',',skiprows=1)
A=3.63*3.1436538617
cases=['ZM05','Z00','ZP05']
D=np.zeros((3,2,48,4,4,10))
E=np.zeros((3,2,48))
res=[]
def write(name,head,rows):
 with open(name+'.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator="\n"); w.writerow(head.split()); w.writerows(rows)
stats=[];records=[]
for i,c in enumerate(cases):
 j=[9,1,5][i]
 pair=[]
 for kind,k,factor in [('potential',j,1),('charge',j+1,A)]:
    x,y=np.loadtxt(R/c/kind/'PLANAR_AVERAGE.dat').T
    np.testing.assert_allclose(x,ref[:,0],atol=.000051)
    diff=y/factor-ref[:,k]
    stats.append([c,kind,max(abs(diff)),np.mean(diff**2)**.5,max(abs(diff))*factor])
    pair.append(diff)
 res.append(pair)
seen=set()
with open(O/'projections.csv') as f:
 for r in list(csv.reader(f))[1:]:
    key=(cases.index(r[0]),['K','Kprime'].index(r[1]),int(r[2])-1,['weight','Mx','My','Mz'].index(r[3]),['1','2','3','tot'].index(r[4]))
    assert key not in seen
    seen.add(key)
    D[key]=r[5:]
assert len(seen)==4608
with open(O/'valley_band_energies.csv') as f:
 rows=list(csv.DictReader(f));assert len(rows)==288
 for r in rows:E[cases.index(r['case']),['K','Kprime'].index(r['valley']),int(r['band'])-1]=float(r['energy_eV'])
write('comparison','case quantity max_abs rms max_abs_native_units',stats)
res=np.array(res)
write('residuals','z_A '+' '.join(c+'_V_eV '+c+'_rho_e_A3' for c in cases),np.c_[ref[:,0],res.reshape(6,-1).T])
print(stats)
W=D[:,:,:,0,:3,:9]
def unit(x):return x/np.maximum(np.linalg.norm(x,axis=-1,keepdims=True),1e-12)
U=unit(W.reshape(3,2,48,27))
matches=[]
for i in (0,2):
 for v in range(2):
    for n in range(23,29):
        sims=U[i,v]@U[1,v,n]
        other=sims.copy();other[n]=-1
        matches.append([cases[i],['K','Kprime'][v],n+1,sims[n],other.argmax()+1,other.max()])
write('tracking','case valley zero_band same_cosine best_other_band other_cosine',matches)
target=[r for r in matches if r[2] in [26,27]]
print(target)
print('Mn d, Se p, spin',W[1,0,23:27,0,4:],W[1,0,23:27,1:,1:4].sum(1),D[:,:,25:27,1:,3,9])
print('mirror',abs(W[2,:,25:27]-W[0,::-1,25:27][:,:,[0,2,1]]).max())
delta=(E[:,0]-E[:,1])*1000
write('splitting','band minus_meV zero_meV plus_meV odd_meV even_residual_meV',np.c_[np.arange(1,49),delta.T,(delta[2]-delta[0])/2,(delta[2]+delta[0])/2-delta[1]])
print(delta[:,25:27])
import textwrap,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
out=Path('figures')
out.mkdir(exist_ok=True)
mpl.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelpad':7,'lines.linewidth':2,'text.color':'#163149','axes.labelcolor':'#163149'})
blue,red,gray='#056894','#bf4627','#64717c'
pdf=PdfPages('P4_F08-F13.pdf')
caps=[]
def start(i,title,yl,spatial=True):
 global fig,ax,code,heading
 code='F%02d'%i
 heading=title
 fig=plt.figure(figsize=(9,6.3))
 fig.text(.09,.935,'1T-MnSe₂    /    SOC    /    Z magnetization',color=blue,weight='bold',size=10)
 fig.text(.945,.935,code,ha='right',weight='bold')
 fig.text(.09,.865,title,weight='bold',size=18)
 ax=fig.add_axes([.135,.29,.805,.455])
 ax.set_axisbelow(True)
 ax.grid(axis='y',alpha=.22)
 ax.set_ylabel(yl)
 if spatial:
    ax.set(xlim=(0,25),xlabel='Height z (Å)')
    for x in [3,18]:ax.axvspan(x,x+4,color='#e9f2f4',zorder=-5)
def curves(x,y,w=None):
 if w is not None: ax.plot(z,w,color=gray,ls=':',label='Zero field')
 ax.plot(z,x,color=red,label='+0.05 eV/Å')
 ax.plot(z,y,color=blue,ls='--',label='−0.05 eV/Å')
def end(cap):
 if code!="F13" and ax.get_legend_handles_labels()[0]: ax.legend(loc='lower left',bbox_to_anchor=(0,1.01),borderaxespad=0,ncol=3,frameon=False,fontsize=10)
 fig.text(.09,.145,textwrap.fill(cap,106),va='top',size=10,linespacing=1.4)
 fig.text(.09,.035,'P4   /   J026     •     48 × 48 × 1     •     Fixed geometry',size=9,color=gray)
 caps.append('## '+code+' — '+heading+'\n\n'+cap)
 for ext in ['pdf','svg','png']:fig.savefig(out/(code+'.'+ext),dpi=400)
 pdf.savefig(fig)
 plt.close(fig)
def base(i,title,yl):
 start(i,title,yl,False)
 ax.set_xlabel('')
 ax.set_xlim(-.55,3.55)
 ax.set_xticks(range(4),['B24','B25','B26','B27'])
def groups(arr,labels,colors):
 for j,(vals,lab,col) in enumerate(zip(arr.T,labels,colors)):
    bars=ax.bar(np.arange(4)+.24*(j-1),vals,.21,label=lab,color=col)
    ax.bar_label(bars,fmt='%.3f',fontsize=9,padding=3)
 ax.set_ylim(0,1.18*arr.max())
base(8,'Mn d-orbital weights at K','Projected weight')
X=W[1,0,23:27,0,4:]
groups(np.c_[X[:,0]+X[:,4],X[:,1]+X[:,3],X[:,2]],['dxy + dx²−y²','dyz + dxz','dz²'],[blue,red,gray])
end('Zero field. Bars sum the indicated Mn orbital columns. In B26 and B27 the dyz and dxz pair contributes about 73% of the printed Mn d weight. The dz² contribution rounds to zero.')
base(9,'Se pz dominates the Se p projection at K','Projected weight')
groups(W[1,0,23:27,1:,1:4].sum(1),['py','pz','px'],[blue,red,gray])
end('Zero field. Each bar sums both Se sites. The pz channel carries 0.290 in B26 and 0.283 in B27. Weights describe the projected part of each state.')
base(10,'The two valleys exchange Se sublayers','Se pz weight')
ax.set_xlim(-.6,5.6)
ax.set_xticks(range(6),['−0.05','0','+0.05']*2)
ax.set_xlabel('VASP EFIELD (eV/Å)')
ax.set_ylim(0,.37)
for i,label in enumerate(['B26','B27']):
 ax.text(1+3*i,.333,label,ha='center',weight='bold')
ax.axvline(2.5,color='#afbbc2',lw=1)
for j,col in enumerate([blue,red]):
 for v in [0,1]:
    vals=W[:,v,25:27,1+j,2].T.flatten()
    ax.bar(np.arange(6)+(v-.5)*.38,vals,.34,color=col,label=['Upper Se','Lower Se'][j] if v==0 else None)
    if j==0:
        for k in range(6):ax.text(k+(v-.5)*.38,.145,['K','K′'][v],color='white',ha='center',weight='bold')
end('Each pair compares K and K′ at one field. The dominant Se pz site is unchanged under field reversal for a given valley and band. Opposite-site pz weights print as 0.000.')
base(11,'Projected spin retains its sign across fields','PROCAR z projection')
for i,col in enumerate([blue,gray,red]):
 for v in [0,1]:
    ax.scatter(np.arange(4)+(i-1)*.22+(v-.5)*.08,D[i,v,23:27,3,3,9],marker=['o','s'][v],s=45,color=col,label=['−0.05','0','+0.05 eV/Å'][i] if not v else None)
ax.axhline(0,lw=1,color=gray)
ax.set_ylim(-.8,.8)
end('Circles mark K and squares mark K′. B26 and B27 have positive projected z components of 0.652 and 0.646 throughout. The values are signed PROCAR projections, not whole-cell moments.')
base(12,'Orbital character tracks the same band index','Cosine similarity')
ax.set_xlim(.93,1.004)
ax.set_xticks([.94,.96,.98,1.0],['0.94','0.96','0.98','1.00'])
ax.set_xlabel('Cosine similarity to the zero-field projection')
ax.set_ylabel('')
ax.set_yticks(range(8),[f'B{t[2]}    '+('K′' if t[1]=='Kprime' else 'K')+('    −0.05' if t[0]=='ZM05' else '    +0.05') for t in target],fontsize=9)
ax.set_position([.23,.29,.71,.455])
ax.set_ylim(7.6,-.6)
for i,t in enumerate(target):
 ax.plot([t[5],t[3]],[i,i],color='#c0ced5')
 for j,c in [(5,red),(3,blue)]: ax.scatter(t[j],i,color=c,zorder=3,label=('Best other band' if j==5 else 'Same band') if not i else None)
end('All eight comparisons rank the same band first among 48 candidates. Similarity uses 27 site and orbital weights. It does not measure wavefunction overlap. Fields are in eV/Å.')
base(13,'VASPKIT and Python agree at the plotted scale','')
fig.delaxes(ax)
for j in range(2):
 ax=fig.add_axes([.135,.55-.26*j,.805,.177])
 for i,c in enumerate([blue,gray,red]):
    ax.scatter(ref[:,0],res[i,j]*[1e6,1e7][j],s=5,color=c,alpha=.65,label=cases[i] if j==1 else None)
 ax.set_xlim(0,25)
 ax.set_ylabel(['ΔV (µeV)','Δρ (10⁻⁷ e/Å³)'][j],fontsize=10)
 ax.axhline(0,color=gray,lw=.6)
 if j==0:ax.set_xticklabels([])
 else:ax.set_xlabel('Height z (Å)')
ax.legend(loc='lower left',bbox_to_anchor=(0,2.53),ncol=3,frameon=False,markerscale=2)
end('Residuals are VASPKIT minus Python for 384 planes per case. Task 316 values were divided by the cell area of 11.41146 Å². Fine vacuum tails fall below the printed VASPKIT resolution.')
pdf.close()
Path('captions.md').write_text('\n\n'.join(caps)+'\n')
