"""Validate the tiling, distinct jobs, and bound signs in recorded CSV runs."""
from pathlib import Path
from decimal import Decimal as D
import csv
root=Path(__file__).resolve().parent/'energy-checks'
def audit(rows, tmin, tmax, expected):
    boxes={}
    for a,b,c,d,n,upper in rows:
        a,b,c,d=map(D,(a,b,c,d))
        assert a<b and c<d and int(n)>0 and D(upper)<0
        assert (a,b,c,d) not in boxes
        boxes[a,b,c,d]=(int(n),D(upper))
    ts=sorted({v for k in boxes for v in k[:2]})
    qs=sorted({v for k in boxes for v in k[2:]})
    assert ts[0]==D(tmin) and ts[-1]==D(tmax)
    assert qs[0]==D('.02') and qs[-1]==D('.9998')
    assert set(boxes)=={(a,b,c,d) for a,b in zip(ts,ts[1:]) for c,d in zip(qs,qs[1:])}
    assert sum(n for n,_ in boxes.values())==expected
    print(expected,'terminal rectangles; maximum upper bound', max(v for _,v in boxes.values()))
with (root/'axis-middle.csv').open() as f:
    audit(list(csv.reader(f)),'-.782277802','1.088166368',5808)
with (root/'upper-boundary.csv').open() as f:
    rows=list(csv.reader(f))
for name,a,b,n in [('annealed','-.782277802','.771416315',21889),
                    ('spectral','.771416314','1.088166368',21138)]:
    audit([r[2:] for r in rows if r[:2]==['middle',name]],a,b,n)
