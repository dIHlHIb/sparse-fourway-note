"""Run the published sequential KaHyPar preset on the three witness patterns."""
import argparse
from collections import Counter
import hashlib
import importlib.metadata
import json
from pathlib import Path
import kahypar

root=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--config",type=Path,required=True)
p.add_argument("--output",type=Path,required=True)
args=p.parse_args()
if importlib.metadata.version("kahypar")!="1.3.7":raise ValueError("reference run requires kahypar==1.3.7")
if hashlib.sha256(args.config.read_bytes()).hexdigest()!="fcac49bf0ba547cabee11f0cdb67a45ac402531a18547db65562afdb810c6466":raise ValueError("different KaHyPar configuration")
args.output.mkdir(parents=True,exist_ok=True)
if any(args.output.iterdir()):raise ValueError("use a new output directory")
rows=[]
instances=json.loads((root/"instances.json").read_text())
for name in ("ch4-4-b1", "Maragal_1", "Trefethen_20b"):
    m=instances[name]
    edges=sorted(tuple(map(int,line.split()[:2])) for line in (root/"witnesses"/(name+".txt")).read_text().splitlines())
    raw="".join(f"{r} {c}\n" for r,c in edges).encode()
    if hashlib.sha256(raw).hexdigest()!=m["coordinate_sha256"]:raise ValueError("input coordinates changed")
    cap=103*((len(edges)+3)//4)//100
    nets=[[] for _ in range(m["rows"]+m["columns"])]
    for v,(r,c) in enumerate(edges):
        nets[r-1].append(v);nets[m["rows"]+c-1].append(v)
    nets=[g for g in nets if g]
    idx=[0];pins=[]
    for g in nets:
        pins.extend(g);idx.append(len(pins))
    best=None
    for seed in range(100):
        h=kahypar.Hypergraph(len(edges),len(nets),idx,pins,4)
        ctx=kahypar.Context();ctx.loadINIconfiguration(str(args.config))
        ctx.setK(4);ctx.setEpsilon(.03);ctx.setCustomTargetBlockWeights([cap]*4)
        ctx.setSeed(seed);ctx.suppressOutput(True)
        kahypar.partition(h,ctx)
        parts=[h.blockID(i)+1 for i in range(len(edges))]
        loads=Counter(parts)
        if set(loads)!={1,2,3,4} or max(loads.values())>cap:raise ValueError("invalid partition")
        score=sum(len({parts[i] for i in g})-1 for g in nets)
        rows.append(dict(matrix=name,seed=seed,volume=score,loads=[loads[k] for k in range(1,5)]))
        if best is None or score<best:
            best=score
            (args.output/(name+".txt")).write_text("".join(f"{r} {c} {b}\n" for (r,c),b in zip(edges,parts)))
    print(name,"best",best,flush=True)
(args.output/"scores.jsonl").write_text("".join(json.dumps(r)+"\n" for r in rows))
