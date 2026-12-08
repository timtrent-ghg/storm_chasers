import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import storm_wv_pipeline as P
CELL, T0, OUT = int(sys.argv[1]), pd.Timestamp(sys.argv[2]), sys.argv[3]
sh=pd.read_csv('storms_19950915_shape.csv',parse_dates=['datetime']); shl=pd.read_csv('storms_19950915_shells.csv',parse_dates=['datetime'])
r=sh[(sh.cell==CELL)&(sh.datetime==T0)].iloc[0]
files=P.gridsat_files('gs95'); lat,lon,ir,wv,_=P.load_gridsat(files[T0])
LAT,LON=np.meshgrid(lat,lon,indexing='ij'); s=P.read_storms('storms_19950915.csv'); st=s[s.datetime==T0].reset_index(drop=True)
lab=P.footprint_labels(st,LAT,LON,ir); k=int(np.flatnonzero(st.cell.values==CELL)[0])
lat0,lon0=r.gs_centroid_lat,r.gs_centroid_lon; c=np.cos(np.deg2rad(lat0)); H=max(4.0,min(8.0,r.gs_a_km*3.2/111))
rows=np.flatnonzero(np.abs(lat-lat0)<=H); dl=(lon-lon0+180)%360-180; cols=np.flatnonzero(np.abs(dl)<=H/c); cols=cols[np.argsort(dl[cols])]
Xg=dl[cols][None,:]*111.32*c; Yg=(lat[rows]-lat0)[:,None]*111.32
th=np.deg2rad(r.gs_orient_deg); ex,ey=np.sin(th),np.cos(th)
u=Xg*ex+Yg*ey; v=-Xg*ey+Yg*ex; rho=np.sqrt((u/r.gs_a_km)**2+(v/r.gs_b_km)**2)
X=lon0+dl[cols]; X=np.where(X>180,X-360,X); Y=lat[rows]
wvcm=LinearSegmentedColormap.from_list('wv',['#ffffff','#9ec9ff','#2a5db0','#202040','#a06020','#ffd060'])
fig,axs=plt.subplots(2,1,figsize=(6,10.5),constrained_layout=True,gridspec_kw=dict(height_ratios=[1.1,1]))
ax=axs[0]
im=ax.pcolormesh(X,Y,wv[np.ix_(rows,cols)],cmap=wvcm,vmin=205,vmax=255,shading='auto',rasterized=True)
ax.contour(X,Y,(lab[np.ix_(rows,cols)]==k).astype(float),levels=[0.5],colors='#c0392b',linewidths=1.3)
for lv,ls in zip([1,1.5,2,3,5],['-','--','--','-.',':']): ax.contour(X,Y,rho,levels=[lv],colors='k',linewidths=0.9,linestyles=ls)
x0=lon0-360 if lon0>180 else lon0; L=2*H
for sgn in [1,-1]:
    a2=th+sgn*np.pi/4; ax.plot([x0-np.sin(a2)*L/c,x0+np.sin(a2)*L/c],[lat0-np.cos(a2)*L,lat0+np.cos(a2)*L],color='0.25',lw=0.7,ls=(0,(4,3)))
md=np.deg2rad(r.motion_dir_deg); A=H*0.35
ax.annotate('',xy=(x0+np.sin(md)*A/c,lat0+np.cos(md)*A),xytext=(x0,lat0),arrowprops=dict(arrowstyle='-|>',color='#d4537e',lw=2))
ax.set_xlim(X.min(),X.max()); ax.set_ylim(Y.min(),Y.max()); ax.set_aspect(1/c)
ax.set_title(f'Storm {CELL}, {T0:%d %b %Y %H} UTC ({lat0:.1f}°N, {x0:.1f}°E)\n'
             f'a = {r.gs_a_km:.0f} km, b = {r.gs_b_km:.0f} km, orientation {r.gs_orient_deg:.0f}°, solidity {r.gs_solidity:.2f}; '
             f'motion {r.motion_speed_ms:.0f} m/s (pink)',fontsize=9)
ax.tick_params(labelsize=8); fig.colorbar(im,ax=ax,orientation='horizontal',shrink=0.8,pad=0.02,label='6.7 µm BT (K)')
ax=axs[1]; x=shl[(shl.cell==CELL)&(shl.datetime==T0)]
order=['1-1.5','1.5-2','2-3','3-5']; xs=np.array([1.25,1.75,2.5,4])
sty={'front':('#d4537e','-','o'),'rear':('#d4537e','--','s'),'along':('#1d4ed8','-','o'),'cross':('#1d4ed8','--','s')}
for sec,(col,ls,mk) in sty.items():
    q=x[x.sector==sec].set_index('shell').wv_clear.reindex(order); ax.plot(xs,q.values,ls=ls,marker=mk,color=col,label=sec)
for key,ls in [('ell_wv_clear_wmean','-'),('ell_wv_clear_median',':')]:
    ax.axhline(r[key],color='0.3',ls=ls,lw=1,label={'ell_wv_clear_wmean':'ellipse-weighted mean, ρ ≤ 5','ell_wv_clear_median':'unweighted median, ρ ≤ 5'}[key])
ax.invert_yaxis(); ax.set_xticks(xs); ax.set_xticklabels(order)
ax.set_xlabel('Shell ρ (storm ellipse units)',fontsize=9); ax.set_ylabel('Clear-sky 6.7 µm BT (K), median (up = moister)',fontsize=9)
ax.set_title('Shell and sector medians for this storm',fontsize=9); ax.legend(fontsize=8,ncol=2); ax.grid(alpha=0.3); ax.tick_params(labelsize=8)
fig.savefig(OUT,dpi=150)
pd.set_option('display.width',200)
print(r[['gs_a_km','gs_b_km','gs_aspect','gs_orient_deg','gs_solidity','gs_nfrag','motion_dir_deg','motion_speed_ms','ell_clear_frac','ell_clear_wfrac','ell_wv_clear_wmean','ell_wv_clear_mean','ell_wv_clear_median','circ_wv_clear_wmean','ell_wv_all_wmean','ell_wv_all_mean']].round(2).to_string())
print(x[x.sector.isin(['front','rear','along','cross'])].pivot(index='sector',columns='shell',values='wv_clear')[order].round(2))
print(x[x.sector.isin(['front','rear','along','cross'])].pivot(index='sector',columns='shell',values='other_frac')[order].round(2))
