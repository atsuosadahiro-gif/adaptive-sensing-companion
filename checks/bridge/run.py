import kernel as k
k.H=k.tables()
for i in range(0,490,10):
    j=i+10
    out=[]
    for lo,hi in zip(k.bins,k.bins[1:]):
        W=max(400,100+15*j//10+(0 if lo<=35 else 50 if lo<=65 else 100))
        out.append(k.ceil(k.cert(i,j,W,lo,hi),10**9))
    print(j,*out,flush=True)
    k.inputs.cache_clear()
