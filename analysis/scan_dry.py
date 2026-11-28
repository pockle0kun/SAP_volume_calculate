"""Threshold scan for dry SAP: count/volume of sieve-size objects vs (sap_ref, s_thr)."""
import sys, json, importlib, numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu
from common import *
step2=importlib.import_module("02_wet_threshold")
name=sys.argv[1]
v=ndi.gaussian_filter(load(name),1.0); Z,H,W=v.shape
c=column_circle(v,Z//3,2*Z//3); Rm=radius_map((H,W),c["cx"],c["cy"])
z0,z1,_=step2.sand_layer(v,Rm<c["r"]-8)
vals=v[z0:z1+1][:,Rm<c["r"]-8].ravel(); t=threshold_otsu(vals[::7])
h,e=np.histogram(vals,600,(0,65535)); x=.5*(e[1:]+e[:-1]); hs=np.convolve(h,np.ones(7)/7,'same'); sand=float(x[x>t][np.argmax(hs[x>t])])
air=float(np.median(v[ndi.distance_transform_edt((v<t)&(Rm<c["r"]-2)[None])>6]))
v=v[z0:z1+1].copy(); m=ndi.uniform_filter(v,(3,9,9)); s=np.sqrt(np.maximum(ndi.uniform_filter(v*v,(3,9,9))-m*m,0))
body=np.broadcast_to((Rm<c["r"]-6)[None],v.shape)
pack_s=s[body&(m>0.5*(air+sand))]
print(name,"air",round(air),"sand",round(sand),"pack s pct",{p:round(float(np.percentile(pack_s,p))) for p in (0.1,0.5,1,2,5,10,50)},flush=True)
res=[]
for sr in (28000,29000,30000,31000,32000):
  for st in (2000,2500,3000,3500,4000):
    lo,hi=.5*(air+sr),.5*(sr+sand)
    seed=(m>lo)&(m<hi)&(s<st)&body
    lab,n=ndi.label(seed,np.ones((3,3,3))); sz=np.bincount(lab.ravel()); sz[0]=0
    ends=np.unique(np.concatenate([lab[:3].ravel(),lab[-3:].ravel()])); sz[ends]=0
    big=sz*VOX_MM3>=0.01
    res.append(dict(sap_ref=sr,s_thr=st,n_seed_ge001=int(big.sum()),seed_vol=float(sz[big].sum()*VOX_MM3)))
    print(sr,st,int(big.sum()),round(float(sz[big].sum()*VOX_MM3),4),flush=True)
save_json(dict(scan=name,air_ref=air,sand_ref=sand,grid=res),f"dry_threshold_scan_{name}.json")
