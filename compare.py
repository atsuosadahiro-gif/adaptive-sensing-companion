from pathlib import Path
assert __debug__
def read(path):
    rows=[list(map(int,line.split())) for line in Path(path).read_text().splitlines()]
    assert len(rows)==49 and all(len(r)==12 and r[0]==10*i for i,r in enumerate(rows,1))
    return [r[1:] for r in rows]
a=read('rc2-table.log')
b=read('checks/bridge/table.log')
ds=[x-y for r,s in zip(a,b) for x,y in zip(r,s)]
assert min(ds)>=0
print('reduced',sum(x>0 for x in ds),'unchanged',ds.count(0),'largest reduction / 1000',max(ds))
for t in (a,b):
    vals=list(map(max,zip(*t[:43])))
    print('column maxima x1000',vals,'overall x1000',max(map(max,t)))
    if t is b:assert '&'.join(map(str,vals)) in Path('main.tex').read_text()
