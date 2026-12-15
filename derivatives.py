"""Relevant analysis routines extracted from the available New Orleans workflow.
Only the change accounting, LEI and figure-rendering routines are included.
The archived full-extent masks are inputs; this package does not retrain or infer a model.
"""
from pathlib import Path
import csv
import numpy as np
import rasterio as rio
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle
from pyproj import Transformer, Geod

def lei_analysis(p1,p2,out):
    with rio.open(p1) as a, rio.open(p2) as b:
     if a.crs!=b.crs or a.transform!=b.transform or a.shape!=b.shape:
      raise ValueError("Inputs must be aligned on the same grid.")
     if a.crs is None or not a.crs.is_projected or a.crs.linear_units.lower() not in ("metre","meter","metres","meters"):
      raise ValueError("Inputs must use a projected metre CRS.")
     if abs(a.transform.a-10)>0.1 or abs(abs(a.transform.e)-10)>0.1 or a.transform.b or a.transform.d:
      raise ValueError("This script expects a north-up nominal 10 m grid.")
     x,y=a.read(1),b.read(1)
     profile=a.profile.copy()
     v=(a.read_masks(1)>0)&(b.read_masks(1)>0)&np.isin(x,[1,2,3,4])&np.isin(y,[1,2,3,4])
     area=abs(a.transform.a*a.transform.e)/1e6
    if not v.any(): raise ValueError("No common valid pixels.")
    x=np.where(v,x,0)
    y=np.where(v,y,0)
    print(f"Common valid area: {v.sum()*area:.4f} km2",flush=True)
    old=v&(x==3); gain=v&(x!=3)&(y==3)
    loss=v&(x==3)&(y!=3)
    t=np.where(v,1+2*(x==3)+(y==3),0).astype('uint8')
    names=['Non-built','Built-up']
    def csvout(name,header,rows):
     with open(out/name,'w',newline='') as f:
      w=csv.writer(f);w.writerow(header);w.writerows(rows)
    def tif(name,z):
     p=profile.copy()
     p.update(driver="GTiff",count=1,dtype="uint8",nodata=0,compress="deflate")
     with rio.open(out/name,"w",**p) as d:
      d.write(z.astype("uint8"),1)
      if name.startswith("LEI_"):
       d.write_colormap(1,{0:(255,255,255,0),1:(35,139,69,255),2:(223,146,31,255),3:(188,63,67,255)})
    csvout('Binary_area.csv',['Class','2015_km2','2026_km2','Change_km2'],[(n,(x[v]==i).sum()*area,(y[v]==i).sum()*area,((y[v]==i).sum()-(x[v]==i).sum())*area) for i,n in zip([1,3],names)])
    csvout('Binary_transition_km2.csv',['2015 / 2026']+names,[[n]+[np.sum(v&(x==i)&(y==j))*area for j in [1,3]] for i,n in zip([1,3],names)])
    tn=['Stable non-built','Gain','Loss','Persistent built']
    csvout('Built_up_transitions.csv',['Transition','Pixels','Area_km2'],[(n,int((t==i).sum()),(t==i).sum()*area) for i,n in enumerate(tn,1)])
    tif('Built_up_change.tif',t)
    if not gain.any(): raise ValueError("No new built-up pixels.")
    labels,n=ndi.label(gain,structure=np.ones((3,3),int)); slices=ndi.find_objects(labels)
    sizes=np.bincount(labels.ravel())
    summary=[]; patches=[]
    for radius in [10,30,50]:
     print(f"Calculating LEI {radius} m...",flush=True)
     # rasterized outward patch buffers, pixel-centre Euclidean distance on nominal 10 m grid
     k=radius//10; yy,xx=np.ogrid[-k:k+1,-k:k+1]; disk=xx*xx+yy*yy<=k*k
     codes=np.zeros(n+1,np.uint8)
     for idx,sl in enumerate(slices,1):
      r,c=sl; rs=slice(max(0,r.start-k),min(x.shape[0],r.stop+k));cs=slice(max(0,c.start-k),min(x.shape[1],c.stop+k))
      p=labels[rs,cs]==idx
      ring=ndi.binary_dilation(p,structure=disk)&~p&v[rs,cs]
      total=ring.sum()
      lei=100*(ring&old[rs,cs]).sum()/total if total else np.nan
      code=0 if not total else 3 if lei==0 else 1 if lei>50 else 2
      codes[idx]=code
      patches.append([radius,idx,int(sizes[idx]),sizes[idx]*area,lei,code])
     z=codes[labels]
     tif(f'LEI_{radius}m.tif',z)
     for code,name in [(1,'Infill'),(2,'Edge expansion'),(3,'Outlying'),(0,'Unclassified')]:
      count=int(np.sum((codes[1:]==code))); pix=int(sizes[1:][codes[1:]==code].sum())
      summary.append([radius,name,count,pix,pix*area,100*pix/gain.sum()])
     if radius==10: primary=z.copy()
    csvout('LEI_metrics.csv',['Buffer_m','Morphology','Patch_count','Pixels','Area_km2','Percent_gain'],summary)
    csvout('LEI_patch_metrics.csv',['Buffer_m','Patch_ID','Pixels','Area_km2','LEI','Morphology_code'],patches)
    def panel(arrays,titles,colors,leg,filename):
     fig,axes=plt.subplots(1,len(arrays),figsize=(6*len(arrays),6),squeeze=False)
     for ax,z,ttl in zip(axes[0],arrays,titles):
      ax.imshow(z,cmap=ListedColormap(colors),vmin=0,vmax=len(colors)-1,interpolation='nearest'); ax.set_title(ttl); ax.axis('off')
     fig.legend([Patch(color=c) for c in colors[1:] ],leg,loc='lower center',ncol=len(leg),frameon=False)
     fig.tight_layout(rect=[0,.07,1,1]);fig.savefig(out/filename,dpi=300,bbox_inches='tight');plt.close(fig)
    panel([x,y],['2015 Hybrid U-Net','2026 Hybrid U-Net'],['white','#2878b5','#ffffff','#d84c43'],['Non-built','Unused code','Built-up'],'Binary_maps.png')
    panel([t],['Mapped built-up transitions, 2015–2026'],['white','#d7e3d5','#eb8b24','#7865bd','#a52525'],tn,'Change_map.png')
    panel([primary],['LEI morphology — nominal 10 m'],['white','#238b45','#df921f','#bc3f43'],['Infill','Edge expansion','Outlying'],'LEI_10m_map.png')
    print("Buffer(m) | Morphology | Patches | Area(km2) | Percent")
    for radius,name,count,pixels,km,percent in summary:
     print(f"{radius:>3} | {name:>15} | {count:>7} | {km:>10.4f} | {percent:>7.2f}")
    (out/"method.txt").write_text("Preliminary mapped Hybrid U-Net results. Built-up=3. Common valid pixels only. Eight-connected gain patches; nominal 10 m grid; pixel-centre disk dilation at 10, 30 and 50 m; ring excludes focal patch and invalid pixels. LEI=100*old built pixels / valid ring pixels. Infill >50; edge >0 to 50; outlying =0. No MMU applied. Independent validation pending. Exact manuscript implementation not verified.",encoding="utf-8")
    print("Saved results:",out,flush=True)

def figure_analysis(p1,p2,out):
    with rio.open(p1) as ds, rio.open(p2) as ls:
     if ds.crs!=ls.crs or ds.transform!=ls.transform or ds.shape!=ls.shape:
      raise ValueError("Change and LEI rasters must have the same grid.")
     if ds.crs is None or not ds.crs.is_projected or ds.crs.linear_units.lower() not in ("metre","meter","metres","meters"):
      raise ValueError("Select rasters in a projected metre CRS.")
     t=ds.read(1)
     lei=ls.read(1)
     gt=ds.transform.to_gdal()
     h,w=t.shape
     tr=Transformer.from_crs(ds.crs,"EPSG:4326",always_xy=True)
     if not np.isin(t,[0,1,2,3,4]).all() or not np.isin(lei,[0,1,2,3]).all():
      raise ValueError("Unexpected raster class codes.")
     if np.any((lei>0)&(t!=2)): raise ValueError("LEI classes must occur only on mapped gain pixels.")
     if any(not np.any(lei==k) for k in (1,2,3)): raise ValueError("All three morphology categories are required for this figure.")
    for name in ("Figure_New_Orleans_BuiltUp_Change.tif","Figure_New_Orleans_LEI_Examples.tif"):
     if (out/name).exists(): raise FileExistsError("Choose a new output folder.")
    geod=Geod(ellps='WGS84')
    def extent(r0,r1,c0,c1):return (gt[0]+c0*gt[1],gt[0]+c1*gt[1],gt[3]+r1*gt[5],gt[3]+r0*gt[5])
    rr,cc=np.where(t>0)
    r0,r1=max(0,rr.min()-45),min(h,rr.max()+46)
    c0,c1=max(0,cc.min()-45),min(w,cc.max()+46)
    ext=extent(r0,r1,c0,c1)
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9,'axes.linewidth':0.8})
    tc=['#e9edf1','#ffffff','#f47716','#1264a3','#454545']
    mc=['#ffffff','#e9e9e9','#454545','#238b45','#ef981b','#1769ac']
    m=np.zeros_like(t);m[t>0]=1;m[t==4]=2
    for i in [1,2,3]:m[lei==i]=i+2
    def ticks(ax,e,n=4):
     xmin,xmax,ymin,ymax=e
     xx=np.linspace(xmin,xmax,n+2)[1:-1]; yy=np.linspace(ymin,ymax,n+2)[1:-1]
     ax.set_xticks(xx);ax.set_yticks(yy)
     ax.set_xticklabels([f'{abs(tr.transform(a,ymin)[0]):.3f}°W' for a in xx],fontsize=7)
     ax.set_yticklabels([f'{tr.transform(xmin,b)[1]:.3f}°N' for b in yy],fontsize=7)
     ax.tick_params(top=True,right=True,direction='out',length=3)
    def scale(ax,e,km):
     xmin,xmax,ymin,ymax=e; dx=xmax-xmin;dy=ymax-ymin
     xx=xmin+dx*.06; yy=ymin+dy*.06
     length=km*1000
     # metre grid scale, approximate ground distance at map scale
     for i in range(2):ax.add_patch(Rectangle((xx+i*length/2,yy),length/2,dy*.013,facecolor='black' if i==0 else 'white',edgecolor='black',lw=.6,zorder=8))
     ax.text(xx,yy+dy*.021,'0',fontsize=7,ha='center',zorder=9,bbox=dict(facecolor='white',edgecolor='none',pad=.4))
     ax.text(xx+length,yy+dy*.021,f'{km:g} km',fontsize=7,ha='center',zorder=9,bbox=dict(facecolor='white',edgecolor='none',pad=.4))
    def north(ax,e):
     xmin,xmax,ymin,ymax=e;dx=xmax-xmin;dy=ymax-ymin
     ax.annotate('GN',xy=(xmax-.07*dx,ymax-.04*dy),xytext=(xmax-.07*dx,ymax-.17*dy),ha='center',va='center',fontsize=10,arrowprops=dict(arrowstyle='-|>',color='black',lw=1.4))
    def panel(ax,z,e,colors,title,km,n=4):
     ax.imshow(z,extent=e,cmap=ListedColormap(colors),vmin=0,vmax=len(colors)-1,interpolation='nearest')
     ax.set_xlim(e[:2]);ax.set_ylim(e[2:]);ax.set_aspect('equal');ticks(ax,e,n);scale(ax,e,km);ax.set_title(title,fontsize=10,fontweight='bold',pad=8)
    fig,ax=plt.subplots(figsize=(7.8,7.1))
    panel(ax,t[r0:r1,c0:c1],ext,tc,'New Orleans mapped built-up transitions (2015–2026)',5)
    north(ax,ext)
    ax.legend(handles=[Patch(facecolor=tc[i],edgecolor='#444444',label=l) for i,l in [(1,'Stable non-built-up'),(4,'Persistent built-up'),(2,'Built-up gain'),(3,'Built-up loss'),(0,'Outside study mask')]],loc='upper left',framealpha=1,fontsize=9)
    fig.subplots_adjust(left=.13,right=.97,top=.93,bottom=.08)
    fig.savefig(out/'Figure_New_Orleans_BuiltUp_Change.tif',dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)
    # select high-density windows with class-specific pixels, avoiding border and choosing distinct centers.
    centers=[]
    for k in (1,2,3):
     score=ndi.uniform_filter((lei==k).astype('float32'),size=71)
     score[:85,:]=0;score[-85:,:]=0;score[:,:85]=0;score[:,-85:]=0
     for r,c in centers:score[max(0,r-150):r+151,max(0,c-150):c+151]=0
     r,c=np.unravel_index(np.argmax(score),score.shape);centers.append((r,c))
    fig=plt.figure(figsize=(12,8.5));gs=fig.add_gridspec(3,3,width_ratios=[2.05,1,1],wspace=.35,hspace=.48,left=.07,right=.97,top=.94,bottom=.13)
    ax=fig.add_subplot(gs[:,0]);panel(ax,m[r0:r1,c0:c1],ext,mc,'(a) New Orleans LEI morphology (10 m)',5);north(ax,ext)
    for j,((r,c),name) in enumerate(zip(centers,['Infill','Edge expansion','Outlying'])):
     letter='ABC'[j]; e=extent(r-85,r+85,c-85,c+85);ez=extent(r-35,r+35,c-35,c+35)
     ax.add_patch(Rectangle((e[0],e[2]),e[1]-e[0],e[3]-e[2],facecolor='none',edgecolor='#a50231',lw=1.5))
     ax.text(e[0],e[3],letter,color='#a50231',fontweight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=1))
     p=fig.add_subplot(gs[j,1]);panel(p,m[r-85:r+85,c-85:c+85],e,mc,f'({chr(98+j)}) {name} ({letter})',.5,2)
     p.add_patch(Rectangle((ez[0],ez[2]),ez[1]-ez[0],ez[3]-ez[2],facecolor='none',edgecolor='#a50231',lw=1.2))
     q=fig.add_subplot(gs[j,2]);panel(q,m[r-35:r+35,c-35:c+35],ez,mc,'Detail',.2,2)
     print(letter,name,tr.transform((ez[0]+ez[1])/2,(ez[2]+ez[3])/2),np.sum(lei[r-35:r+35,c-35:c+35]==j+1))
    fig.legend(handles=[Patch(facecolor=mc[i],edgecolor='#555',label=l) for i,l in [(1,'Other valid land/water'),(2,'Persistent built-up'),(3,'Infill'),(4,'Edge expansion'),(5,'Outlying')]],loc='lower center',ncol=3,frameon=False,fontsize=9,bbox_to_anchor=(.5,.035))
    fig.savefig(out/'Figure_New_Orleans_LEI_Examples.tif',dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)

    print("600 DPI TIFF figures saved:",out)
