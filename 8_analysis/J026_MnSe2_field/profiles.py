from pathlib import Path
import hashlib,os,textwrap
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
os.chdir(Path(__file__).resolve().parent)
src=Path('data')
for line in (src/'SHA256SUMS').read_text().splitlines():
    h,f=line.split()
    if hashlib.sha256((src/f).read_bytes()).hexdigest()!=h: raise ValueError(f)
out=Path('figures')
out.mkdir(exist_ok=True)
z,v,r,d0,h0,p,a,d,h,m,b,e,g=np.loadtxt(src/'profiles.csv',delimiter=',',skiprows=1).T
np.testing.assert_allclose(z,np.arange(384)*25/384)
np.testing.assert_allclose([d0,h0,d,h,e,g],[z*0,z*0,p-v,a-r,m-v,b-r],atol=1e-12)
vol=25*3.63*3.1436538617
lo=(z>=3)&(z<=7)
hi=(z>=18)&(z<=22)
edge=(z<3)|(z>22)
rev=(-np.arange(len(z)))%len(z)
res=p-m[rev]
res=(res-res[lo|hi].mean())*1000
def rms(x):return np.sqrt(np.mean(x*x))
def slope(x,w):return np.polyfit(z[w],x[w],1)[0]
with open('checks.txt','w') as f:
 for name,V,R,D in [('Z00',v,r,d0),('ZP05',p,a,d),('ZM05',m,b,e)]:
    print(name,'electrons',R.mean()*vol,'edge peak abs e/A3',abs(R[edge]).max(),'edge integral abs e',abs(R[edge]).sum()*vol/384,'max adjacent induced step eV',max(abs(np.roll(D,-1)-D)),'step starts A',z[abs(np.roll(D,-1)-D).argmax()],file=f)
    print('delta slopes eV/A',slope(D,lo),slope(D,hi),'window difference meV',1000*(V[hi].mean()-V[lo].mean()),file=f)
 print('mirror RMS vacuum/full meV',rms(res[lo|hi]),rms(res),'max abs meV',max(abs(res)),file=f)
 print('max vacuum mirror density residual',max(abs((a-b[rev])[lo|hi])),file=f)
 for w in [lo,hi]: print('odd and even residual slopes',slope((d-e)/2,w),slope((d+e)/2,w),file=f)
rows=np.loadtxt('data/valleys.csv',delimiter=',',skiprows=1)
fields=np.array([-.05,0,.05])
T=np.stack([rows[rows[:,0]==x] for x in fields])
np.testing.assert_equal(T[:,:,1],np.tile(np.arange(24,30),(3,1)))
delta=(T[:,:,2]-T[:,:,3])*1000
np.testing.assert_allclose(delta,T[:,:,4],atol=1e-8)
sep=(T[:,3,2:4]-T[:,2,2:4])*1000
np.savetxt('band_summary.csv',np.c_[np.arange(24,30),delta.T,(delta[2]-delta[0])/2,(delta[2]+delta[0])/2-delta[1]],delimiter=',',header='band,minus_meV,zero_meV,plus_meV,odd_meV,even_residual_meV',comments='',fmt='%.6f')
mpl.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelpad':7,'lines.linewidth':2,'text.color':'#163149','axes.labelcolor':'#163149'})
blue,red,gray='#056894','#bf4627','#64717c'
pdf=PdfPages('P4_J026_figures.pdf')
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
 ax.grid(axis='y',alpha=.22)
 ax.set_ylabel(yl)
 if spatial:
    ax.set(xlim=(0,25),xlabel='Height z (Å)')
    for x in [3,18]:ax.axvspan(x,x+4,color='#e9f2f4',zorder=-5)
 else:ax.set(xticks=fields,xlim=(-.061,.061),xlabel='VASP EFIELD (eV/Å)')
def curves(x,y,w=None):
 if w is not None: ax.plot(z,w,color=gray,ls=':',label='Zero field')
 ax.plot(z,x,color=red,label='+0.05 eV/Å')
 ax.plot(z,y,color=blue,ls='--',label='−0.05 eV/Å')
def end(cap):
 ax.legend(loc='lower left',bbox_to_anchor=(0,1.01),borderaxespad=0,ncol=3,frameon=False,fontsize=10)
 fig.text(.09,.145,textwrap.fill(cap,106),va='top',size=10,linespacing=1.4)
 fig.text(.09,.035,'P4   /   J026     •     48 × 48 × 1     •     Fixed geometry',size=9,color=gray)
 caps.append('## '+code+' — '+heading+'\n\n'+cap)
 for ext in ['pdf','svg','png']:fig.savefig(out/(code+'.'+ext),dpi=400)
 pdf.savefig(fig)
 plt.close(fig)
start(1,'Planar potential across the monolayer','LOCPOT (eV)')
curves(p,m,v)
end('The slab is centered at 12.5 Å. Shading marks the two vacuum fits at 3–7 and 18–22 Å. The three profiles overlap near the slab. Potential offsets depend on the reference.')
start(2,'The vacuum slope reverses with the field','V(field) − V(0) (eV)')
curves(d,e)
end('The field-odd slopes are −0.050013 and −0.050012 eV/Å in the shaded windows. The sharp change at the periodic edge lies outside both fits. Differences use the stored potential offsets.')
start(3,'Electron density at the cell boundaries','|Planar density| (e/Å³)')
ax.set_yscale('log')
curves(abs(a),abs(b),abs(r))
end('Absolute values show small signed oscillations on a log scale. Within 3 Å of either cell edge, the largest sampled magnitude is 5.09 × 10⁻⁸ e/Å³. A single cell height cannot establish vacuum convergence.')
start(4,'Field-induced electron redistribution','Density change (10⁻⁴ e/Å³)')
curves(h*1e4,g*1e4)
ax.set_xlim(8,17)
for xx in [11.048,12.5,13.952]:ax.axvline(xx,color=gray,lw=.9,ls=':')
end('Each curve subtracts the zero-field electron density. Dotted lines mark lower Se, Mn and upper Se. Positive values indicate increased electron density. The view is restricted to the slab region.')
start(5,'Potential symmetry under field reversal','Mirror residual (meV)')
ax.plot(z,res,color=blue,label='V(+E, z) − V(−E, −z) − offset')
ax.axhline(0,color=gray,ls=':',lw=1)
end('Reflection uses periodic indexing. One constant was removed using the pooled shaded windows. The vacuum RMS residual is 0.102 meV. This is a potential comparison, not an uncertainty on band energies.')
for i,Y,title,yl,labels,cap in [(6,delta[:,2:4],'Field reversal exchanges the lower valley','E(K) − E(K′) (meV)',['Band 26','Band 27'],'Both states are unoccupied at K and K′. Lines connect three sampled fields as a visual guide. One nonzero field magnitude cannot establish linearity.'),(7,sep,'The band spacing exchanges between valleys','E₂₇ − E₂₆ (meV)',['K','K′'],'The zero-field intravalley spacing is 61.407 meV. At +0.05 eV/Å it becomes 64.613 meV at K and 58.202 meV at K′. Lines guide the eye.')]:
 start(i,title,yl,False)
 for j,c in enumerate([blue,red]):
    ax.plot(fields,Y[:,j],['o-','s--'][j],color=c,label=labels[j],ms=7)
    for k in (0,2):
        ax.annotate(f'{Y[k,j]:.3f}',(fields[k],Y[k,j]),xytext=(10 if k==0 else -10,7 if Y[k,j]>Y[1,j] else -15),textcoords='offset points',ha='left' if k==0 else 'right',color=c)
 ax.margins(y=.18)
 end(cap)
pdf.close()
Path('captions.md').write_text('\n\n'.join(caps)+'\n')
