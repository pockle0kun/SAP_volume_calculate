"""Pure-phase gray values at original resolution (7.1 um), sand layer, 5 slices per scan.
pore fluid = >=3 px from any sand pixel (dry: air, wet: water); quartz = >=4 px inside a grain.
Gray scale is the same as the binned stacks (4x4x4 average binning keeps the scale)."""
import json, numpy as np, tifffile, importlib
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu
from common import ROOT, OUT, save_json
F=importlib.import_module("06_fullres_water").FOLDERS
out={}
for name,folder in F.items():
    files=sorted((ROOT/folder).glob("*.tif"))
    T=json.load(open(OUT/(f"threshold_{name}.json")))
    z0,z1=T["sand_layer_z"]; c=T["circle"]
    res=dict(pore=[],quartz=[],otsu=[])
    for b in np.linspace(z0+10,z1-10,5).astype(int):
        img=ndi.gaussian_filter(tifffile.imread(files[4*b+1]).astype(np.float32),1.0)
        H,W=img.shape; yy,xx=np.mgrid[:H,:W]; rr=np.hypot(xx-(c["cx"]*4+1.5),yy-(c["cy"]*4+1.5))
        inn=rr<c["r"]*4-60
        t=threshold_otsu(img[inn][::5]); sand=img>=t
        p=img[inn&(ndi.distance_transform_edt(~sand)>=3)]; q=img[inn&(ndi.distance_transform_edt(sand)>=4)]
        res["pore"].append(float(np.median(p))); res["quartz"].append(float(np.median(q))); res["otsu"].append(float(t))
    out[name]={k:dict(values=[round(x) for x in vv],median=float(np.median(vv)),spread=float(np.ptp(vv))) for k,vv in res.items()}
    print(name,{k:(round(d["median"]),round(d["spread"])) for k,d in out[name].items()},flush=True)
save_json(out,"fullres_refs.json")
