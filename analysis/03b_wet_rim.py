"""Step 3b: rim sensitivity of the wet gel volume.
The opening (radius r) rounds off the gel surface. Where the gel touches pore water
the boundary has no gray-value contrast at all (gel ~ water), so the true surface
is uncertain by about one pore size. Upper bound: grow the opened gel back by
k = 1..r voxels, but only into dark (< T) voxels (geodesic dilation)."""
import json, numpy as np, tifffile
from scipy import ndimage as ndi
from common import load, radius_map, OUT, save_json, VOX_MM3
out={}
for name in ["wet_EFP","wet_ZEB"]:
    S=json.load(open(OUT/f"wet_summary_{name}.json")); T=json.load(open(OUT/f"threshold_{name}.json")); c=T["circle"]
    v=ndi.gaussian_filter(load(name),1.0); Z,H,W=v.shape
    lab=tifffile.imread(OUT/f"wet_labels_{name}.tif")
    import csv
    keep=[int(o["id"]) for o in csv.DictReader(open(OUT/f"wet_objects_{name}.csv")) if o["klass"]=="gel"]
    g=np.isin(lab,keep)
    surf=np.load(OUT/f"surface_{name}.npy"); zz=np.arange(Z)[:,None,None]
    dark=(v<S["threshold"])&(radius_map((H,W),c["cx"],c["cy"])<c["r"]-2)[None]&(zz>=surf[None]+3)&(zz<=T["sand_layer_z"][1])
    vols=[float(g.sum()*VOX_MM3)]
    st=ndi.generate_binary_structure(3,1)
    for k in range(1,S["opening_radius_vox"]+1):
        g=ndi.binary_dilation(g,st)&dark|g
        vols.append(float(g.sum()*VOX_MM3))
    out[name]=dict(gel_volume_by_regrow_vox=vols)
    print(name,[round(x,3) for x in vols],flush=True)
save_json(out,"wet_rim_sensitivity.json")
