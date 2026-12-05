import numpy as np, pickle, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,
 'grid.color':'#e6e6e6','grid.linewidth':0.6,'axes.edgecolor':'#666666','xtick.color':'#666666',
 'ytick.color':'#666666','legend.frameon':False,'lines.linewidth':1.6,'savefig.bbox':'tight','font.family':'serif'})
F='../report/figs/'
C={'upwind':'#257de0','linearUpwind':'#f47230','LUST':'#00b894','cubic':'#f2a600','QUICK polynomial':'#008a17'}
W={'upwind':[0,1,0,0],'linearUpwind':[-.25,1,.25,0],'LUST':[-1/16,.625,.4375,0],
   'cubic':[-1/16,9/16,9/16,-1/16],'QUICK polynomial':[-1/8,6/8,3/8,0]}
th=np.linspace(1e-4,np.pi,400); off=np.array([-1,0,1,2])
fig,axs=plt.subplots(1,2,figsize=(6.6,2.8))
for k,w in W.items():
    Ff=(np.array(w)[None,:]*np.exp(1j*np.outer(th,off))).sum(1)
    kap=-1j*Ff*(1-np.exp(-1j*th))          # modified wavenumber * dx
    vg=np.gradient(kap.real,th)
    ls='--' if k=='cubic' else '-'
    axs[0].plot(th/np.pi,vg,color=C[k],label=k,lw=2.2 if k=='cubic' else 1.4)
    axs[1].plot(th/np.pi,-kap.imag,color=C[k],label=k,lw=2.2 if k=='cubic' else 1.4)
axs[0].axhline(1,color='#191919',lw=0.8,ls='--'); axs[0].axhline(0,color='#999999',lw=0.6)
axs[0].set_xlabel(r'wavenumber $k\Delta x/\pi$'); axs[0].set_ylabel(r'group velocity $v_g/U$')
axs[0].set_title('(a) speed of a wave packet',loc='left',fontsize=9)
axs[0].annotate('cubic: $-1.5U$ for\n2-cell wiggles',xy=(1,-1.5),xytext=(0.05,-1.7),fontsize=7.5,
   arrowprops=dict(arrowstyle='->',color='#666666',lw=0.7))
axs[1].set_xlabel(r'wavenumber $k\Delta x/\pi$'); axs[1].set_ylabel(r'damping rate $\times\,\Delta x/U$')
axs[1].set_title('(b) numerical damping',loc='left',fontsize=9)
axs[1].legend(fontsize=7.5,loc='upper left')
fig.tight_layout(); fig.savefig(F+'dispersion_theory.pdf'); plt.close()

o=pickle.load(open('cubic_xt.pkl','rb')); x=-5+0.01*(np.arange(1000)+0.5)
ts=np.array(sorted(o)); Z=np.array([o[t] for t in ts])
cm=LinearSegmentedColormap.from_list('d',['#165aa8','#8ab8ee','#f0f0f0','#f7a77a','#c4490e'])
fig,ax=plt.subplots(figsize=(6.6,3.4))
pc=ax.pcolormesh(x,ts,Z,cmap=cm,norm=TwoSlopeNorm(vmin=-0.05,vcenter=0,vmax=0.05),shading='auto',rasterized=True)
ax.grid(False)
for x0 in (-0.5,0.5):
    tt=np.linspace(0,(x0+5)/1.5,50); ax.plot(x0-1.5*tt,tt,color='#191919',ls='--',lw=0.9)
tt=np.linspace(3.0,5,20); ax.plot(-5+(tt-3.0),tt,color='#191919',ls=':',lw=1.1)
bb=dict(facecolor='white',edgecolor='none',alpha=0.85,pad=1.5)
ax.text(-4.85,0.35,'wiggles travel upstream\nat $-1.5$ m/s (dashed)',fontsize=7.5,bbox=bb)
ax.text(2.2,0.6,'physical pulse, $+1$ m/s',fontsize=7.5,bbox=bb)
ax.text(-2.6,4.4,'fake pulse enters\nat $t\\approx3$ s, $+1$ m/s',fontsize=7.5,bbox=bb)
ax.set_xlabel('x [m]'); ax.set_ylabel('t [s]'); ax.set_xlim(-5,5); ax.set_ylim(0,5)
cb=fig.colorbar(pc,ax=ax,pad=0.02,extend='both'); cb.set_label('T (colour clipped at $\\pm0.05$)')
fig.savefig(F+'cubic_xt.pdf',dpi=200); plt.close()
print('ok')
