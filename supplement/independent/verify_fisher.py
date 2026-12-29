"""Independent exact Python certificate for arbitrary nested partition caps.
All integral contributions use 16*lcm(1..16) in the denominator. No dependencies.
"""
from fractions import Fraction
from math import lcm
from time import monotonic
N=16
M=(1<<N)-1
L=lcm(*range(1,N+1))
DEN=N*L
Q=(1,7,9,10,11,14); W=(3,2,2,1,2,2)
neg=-10**12

def contribution(mask):
    xs=[x for x in range(N) if mask>>x&1]
    return L//len(xs)*sum(w*sum(1-2*((x&q).bit_count()%2) for x in xs)**2 for q,w in zip(Q,W))
def translate(mask,x):
    # translate all labels in F2^4 without altering cardinality
    out=0
    while mask:
        low=mask&-mask; mask-=low
        out|=1<<((low.bit_length()-1)^x)
    return out
t0=monotonic()
canon=[-1]*(M+1);canon[0]=0
reps=[]
for s in range(1,M+1):
    if canon[s]<0:
        orb={translate(s,x) for x in range(N)}
        r=min(orb)
        assert r==s
        for t in orb: canon[t]=r
        reps.append(r)
reps.sort(key=int.bit_count)
cost={s:contribution(s) for s in reps}
G={};H={}
for s in reps:
    n=s.bit_count(); pairs=set()
    sub=(s-1)&s; anchor=s&-s
    while sub:
        if sub&anchor:
            pairs.add((canon[sub],canon[s^sub]))
        sub=(sub-1)&s
    # Each partition has exactly one cell containing an anchor.
    g=[neg]*9;g[1]=cost[s]
    for a,b in pairs:
        for k in range(1,min(7,b.bit_count())+1):
            g[k+1]=max(g[k+1],cost[a]+G[b][k])
    G[s]=g
    # Maximum contribution over two nested levels for a,b exact cell counts,
    # with unrestricted fan-out. No need to compute for FULL: a single first
    # cell contributes 0; the next two individually have maxima 6 and 9.
    if s==M:continue
    h=[[neg]*9 for _ in range(4)]
    for k in range(1,min(n,8)+1):
        h[1][k]=cost[s]+g[k]
    for a,b in pairs:
        ga=G[a]; hb=H[b]; ca=cost[a]
        for s2 in range(1,min(2,b.bit_count())+1):
            row=hb[s2]; out=h[s2+1]
            for b3 in range(s2,min(7,b.bit_count())+1):
                val=row[b3]+ca
                for a3 in range(1,min(8-b3,a.bit_count())+1):
                    v=val+ga[a3]
                    if v>out[b3+a3]:out[b3+a3]=v
    H[s]=h
assert [G[M][k] for k in (2,4,8)]==[3*DEN,6*DEN,9*DEN]
best=15*DEN # a single root is bounded above by separately optimal later levels
rootpairs={(canon[s],canon[M^s]) for s in range(1,M,2)}
for a,b in rootpairs:
    base=cost[a]+cost[b]
    for l2 in (1,2,3):
        for r2 in range(1,5-l2):
            x=H[a][l2];y=H[b][r2]
            for l3 in range(l2,8):
                for r3 in range(r2,9-l3):
                    v=base+x[l3]+y[r3]
                    if v>best:best=v
assert best==17*DEN, Fraction(best,DEN)
# Direct, deliberately separate reconstruction and rational summation of
# a non-balanced feasible witness produced by the C++ computation.
levels=[[10305,55230],[10305,5250,33300,16680],[65,10240,130,5120,20,33280,40,16640]]
scores=[]
for ell,parts in enumerate(levels):
    assert len(parts)<=2**(ell+1)
    union=0
    for p in parts:
        assert p>0 and union&p==0;union|=p
        if ell: assert sum((p&par)==p for par in levels[ell-1])==1
    assert union==M
    scores.append(sum(Fraction(contribution(p),DEN) for p in parts))
assert sum(scores)==17
print('translation orbits',len(reps),'root pair orbits',len(rootpairs))
print('single-level',*[Fraction(G[M][k],DEN) for k in (2,4,8)])
print('witness',scores,'sum',sum(scores))
print('optimum',Fraction(best,DEN),'seconds',round(monotonic()-t0,2))
