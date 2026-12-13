import random,sys
rows=[l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
n=len(rows)-1
assert all(len(rows[a])==n-a+1 for a in range(n+1))
col=lambda a,b,c:int(rows[a][b])
# 1) sampled direct check on [3]^n: random combinatorial lines
random.seed(1);bad=0;N=3_000_000
for _ in range(N):
    w=[random.randrange(4) for _ in range(n)]  # 3 = active coordinate
    k=w.count(3)
    if k==0: continue
    cs=[]
    for L in range(3):
        v=[L if x==3 else x for x in w]
        cs.append(col(v.count(0),v.count(1),v.count(2)))
    if cs[0]==cs[1]==cs[2]: bad+=1
print("n",n,"lineas muestreadas",N,"monocromaticas",bad)
# 2) exhaustive corner triples, fresh code
m=0
for k in range(1,n+1):
    for a in range(n-k+1):
        for b in range(n-k-a+1):
            c=n-k-a-b
            if col(a+k,b,c)==col(a,b+k,c)==col(a,b,c+k): m+=1
print("tripletas monocromaticas:",m)
