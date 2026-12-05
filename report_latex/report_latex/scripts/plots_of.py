import numpy as np, pickle, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
D=pickle.load(open('/home/claude/work/of_data.pkl','rb'))
x=-5+0.01*(np.arange(1000)+0.5)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
 'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'axes.edgecolor':'#666666',
 'xtick.color':'#666666','ytick.color':'#666666','legend.frameon':False,'lines.linewidth':1.6,
 'savefig.bbox':'tight','font.family':'serif'})
C=['#257de0','#f47230','#00b894','#f2a600','#ee7fac','#008a17']
SCH=['upwind','linearUpwind','quadratic','cubic','vanLeer','QUICK']
LAB={'quadratic':'LUST (quadratic case)'}
lab=lambda s: LAB.get(s,s)
DIFF=[('baseCase','0'),('baseCase_0.0001','1e-4'),('baseCase_0.01','1e-2'),('baseCase_1','1')]
F='../report/figs/'
def exact(t): return ((x>-0.5+t)&(x<0.5+t)).astype(float)

cm=LinearSegmentedColormap.from_list('b',['#f3f7fd','#9cc3f2','#257de0','#0b3a73'])
fig,axs=plt.subplots(5,1,figsize=(6.5,3.6),sharex=True)
rows=[('t = 0 (initial)',D['baseCase'][0.0])]+[(f'$D_T$ = {l} m$^2$/s, t = 5 s',D[c][5.0]) for c,l in DIFF]
for ax,(l,T) in zip(axs,rows):
    im=ax.imshow(T[None,:],aspect='auto',cmap=cm,vmin=0,vmax=1,extent=[-5,5,0,1])
    ax.set_yticks([]); ax.grid(False); ax.set_ylabel(l,rotation=0,ha='right',va='center',fontsize=8)
    for s in ax.spines.values(): s.set_visible(False)
axs[-1].set_xlabel('x [m]')
cb=fig.colorbar(im,ax=axs,fraction=0.03,pad=0.02); cb.set_label('T')
fig.savefig(F+'diffusion_contours.pdf'); plt.close()

fig,ax=plt.subplots(figsize=(6.5,3.2))
ax.plot(x,exact(0),color='#999999',ls='--',lw=1.2,label='Initial (t = 0)')
for i,(c,l) in enumerate(DIFF):
    ax.plot(x,D[c][5.0],color=C[i],label=f'$D_T$ = {l}',lw=2.6 if i==0 else 1.6,zorder=2 if i==0 else 3)
ax.set_xlim(-5,5); ax.set_ylim(-0.05,1.1); ax.set_xlabel('x [m]'); ax.set_ylabel('T')
ax.set_title('Pure diffusion (U = 0): temperature at t = 5 s',loc='left',fontsize=10)
ax.legend(loc='upper right',fontsize=8); fig.savefig(F+'diffusion_profiles.pdf'); plt.close()

fig,ax=plt.subplots(figsize=(6.5,3.6))
ax.plot(x,exact(4),color='#191919',lw=1.0,ls='--',label='Exact')
for i,s in enumerate(SCH): ax.plot(x,D['conv_'+s][4.0],color=C[i],lw=1.4,label=lab(s))
ax.set_xlim(3.2,4.8); ax.set_ylim(-0.15,1.15); ax.set_xlabel('x [m]'); ax.set_ylabel('T')
ax.set_title('Pure advection (U = 1 m/s): profiles at t = 4 s',loc='left',fontsize=10)
ax.legend(ncol=4,fontsize=8,loc='upper center',bbox_to_anchor=(0.5,-0.15))
fig.savefig(F+'convection_overlay_t4.pdf'); plt.close()

fig,axs=plt.subplots(2,3,figsize=(6.5,4.2),sharex=True,sharey=True)
for i,(ax,s) in enumerate(zip(axs.flat,SCH)):
    T=D['conv_'+s][4.0]
    ax.plot(x,exact(4),color='#999999',lw=1.0,ls='--'); ax.plot(x,T,color=C[i],lw=1.6)
    ax.set_title(f'{lab(s)}\nmax {T.max():.3f}, min {T.min():+.3f}',fontsize=8,loc='left')
    ax.set_xlim(3.2,4.8); ax.set_ylim(-0.15,1.15)
for ax in axs[-1]: ax.set_xlabel('x [m]')
for ax in axs[:,0]: ax.set_ylabel('T')
fig.suptitle('Each scheme vs. exact solution (dashed), t = 4 s',x=0.02,ha='left',fontsize=10)
fig.tight_layout(); fig.savefig(F+'convection_multiples_t4.pdf'); plt.close()

fig,axs=plt.subplots(2,1,figsize=(6.5,5),sharex=True)
for ax,t in zip(axs,[0.0,5.0]):
    ax.plot(x,exact(t),color='#191919',lw=1.0,ls='--',label='Exact')
    for i,s in enumerate(SCH): ax.plot(x,D['conv_'+s][t],color=C[i],lw=1.4,label=lab(s))
    ax.set_ylim(-0.15,1.15); ax.set_ylabel('T'); ax.set_title(f't = {t:g} s',loc='left',fontsize=10)
axs[1].set_xlabel('x [m]'); axs[1].set_xlim(-5,5); axs[0].legend(ncol=4,fontsize=7.5,loc='upper left')
fig.tight_layout(); fig.savefig(F+'convection_t0_t5.pdf'); plt.close()

fig,ax=plt.subplots(figsize=(6.5,3.0))
seq=['#9cc3f2','#4f94e6','#165aa8','#0b3a73']
for j,t in enumerate([0.0,4.0,4.5,5.0]):
    ax.plot(x,D['conv_cubic'][t],color=seq[j],lw=1.3,label=f't = {t:g} s')
ax.set_xlim(-5,5); ax.set_xlabel('x [m]'); ax.set_ylabel('T')
ax.set_title('cubic: solution over the whole tube',loc='left',fontsize=10)
ax.legend(ncol=4,fontsize=7.5,loc='upper center',bbox_to_anchor=(0.5,-0.2))
fig.savefig(F+'cubic_history.pdf'); plt.close()
print('ok')
