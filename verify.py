"""Exact offline replay, Python standard library only.
Independent of exact.cpp: XOR-translation orbits, topological subset-size order,
combined DP passes, and restricted-growth brute force on small test universes.
"""
from math import lcm
from fractions import Fraction
from itertools import product
from time import perf_counter
import json
from pathlib import Path
Q=(1,7,9,10,11,14); W=(3,2,2,1,2,2)

def require(condition, message):
    """Fail closed even when Python runs with -O or -OO."""
    if not condition:
        raise RuntimeError("Verification failed: " + message)

def check_capacities(n, caps):
    # The first-stage recurrence explicitly enumerates one or two blocks only.
    require(isinstance(caps, tuple) and len(caps) == 3 and
            all(type(k) is int for k in caps), 'capacity tuple of three integers')
    require(caps[0] == 2, 'first capacity must be two')
    require(2 <= caps[1] <= caps[2] <= n,
            'nondecreasing remaining capacities within universe')

def solve(n, qs, ws, caps):
    require(n>0 and n&(n-1)==0, 'domain cardinality is a power of two')
    check_capacities(n, caps)
    amax,bmax=caps[1:]; stride=bmax+1; N=1<<n; whole=N-1; L=lcm(*range(1,n+1)); D=n*L
    sizes=[s.bit_count() for s in range(N)]
    v=[0]*N
    for s in range(1,N):
        elems=[x for x in range(n) if s>>x&1]
        v[s]=sum(w*sum((-1)**((q&x).bit_count()%2) for x in elems)**2 for q,w in zip(qs,ws))*(L//len(elems))
    orbit=[-1]*N; orbit[0]=0; reps=[]
    for s in range(1,N):
        if orbit[s]>=0: continue
        reps.append(s)
        elements=[x for x in range(n) if s>>x&1]
        for d in range(n):
            A=sum(1<<(x^d) for x in elements)
            require(orbit[A] in (-1,s) and v[A]==v[s], 'translation orbit is consistent')
            orbit[A]=s
    require(all(s>=0 for s in orbit), 'all subsets have representatives')
    reps.sort(key=lambda s:(sizes[s],s)); P={};H={};B={};F={}
    # The empty remainder is handled explicitly; all proper blocks computed earlier by cardinality.
    for s in reps:
        r=s.bit_count(); base=v[s]; p=[-1]*stride; p[1]=base
        h=[-1]*((amax+1)*stride)
        b=[0,-1,-1,-1]; bal=[0,-1,-1,-1]
        root=s&-s; m=s^root;t=m
        while True:
            A=t|root;C=s^A
            if C:
                x,y=orbit[A],orbit[C]; pp=P[x];pr=P[y];hr=H[y]; xa=sizes[A];yc=sizes[C]
                ca=v[A]; cc=v[C]
                for k in range(1,min(yc,bmax-1)+1):
                    candidate=ca+pr[k]
                    if candidate>p[k+1]:p[k+1]=candidate
                for a in range(2,min(amax,yc+1)+1):
                    dest=a*stride;old=(a-1)*stride
                    for j in range(1,min(xa,bmax-a+1)+1):
                        first=ca+pp[j]
                        for k in range(a-1,min(yc,bmax-j)+1):
                            z=hr[old+k]
                            if z<0:continue
                            idx=dest+j+k;candidate=first+z
                            if candidate>h[idx]:h[idx]=candidate
                for d in (1,2,3):
                    z=ca+cc+B[x][d-1]+B[y][d-1]
                    if z>b[d]:b[d]=z
                    if xa==yc and F[x][d-1]>=0 and F[y][d-1]>=0:
                        z=ca+cc+F[x][d-1]+F[y][d-1]
                        if z>bal[d]:bal[d]=z
            if t==0:break
            t=(t-1)&m
        for k in range(1,min(bmax,r)+1):h[stride+k]=base+p[k]
        for d in (1,2,3):b[d]=max(b[d],base+b[d-1])
        P[s]=p;H[s]=h;B[s]=b;F[s]=bal
    vals={}
    for a in range(1,amax+1):
        for b in range(a,bmax+1):vals[(1,a,b)]=v[whole]+H[whole][a*stride+b]
    for a in range(2,amax+1):
        for b in range(a,bmax+1):vals[(2,a,b)]=-1
    root=whole&-whole;m=whole^root;t=m
    # A and C are the actual complementary children. Canonicalize each independently:
    # x and y need not be complementary masks. H is invariant under translation;
    # each representative's optimizing subchain can be translated back into its
    # own actual child. Only the values are combined, never masks in the two
    # independently translated coordinate systems. Cache by the ordered pair.
    seen=set()
    while True:
        A=t|root;C=whole^A
        if C:
            x,y=orbit[A],orbit[C]
            if (x,y) not in seen:
                seen.add((x,y)); hx,hy=H[x],H[y]; base=v[A]+v[C]
                for a in range(2,amax+1):
                    for b in range(a,bmax+1):
                        for a1 in range(1,a):
                            for b1 in range(a1,b-(a-a1)+1):
                                z=hx[a1*stride+b1];u=hy[(a-a1)*stride+b-b1]
                                if min(z,u)>=0 and base+z+u>vals[(2,a,b)]:vals[(2,a,b)]=base+z+u
        if t==0:break
        t=(t-1)&m
    return {'scale':D,'orbit_reps':len(reps),'root_pair_orbits':len(seen),'P':P[whole],'balanced':F[whole],'binary':B[whole],'vals':vals,'cell':v}

def brute_partitions(n):
    # Restricted growth strings, a completely different small-instance exhaustive enumerator.
    def go(labels,maxlabel):
        if len(labels)==n:
            blocks=[0]*(maxlabel+1)
            for i,v in enumerate(labels):blocks[v]|=1<<i
            yield tuple(blocks);return
        for k in range(maxlabel+2):yield from go(labels+[k],max(maxlabel,k))
    yield from go([0],0)

def refines(p,q):return all(any(a&b==a for b in p) for a in q)
def isbinary(p,q):return refines(p,q) and all(sum(a&b==a for a in q)<=2 for b in p)
def capacity_boundary_tests():
    check_capacities(4, (2, 3, 4))
    check_capacities(16, (2, 4, 8))
    cases = [
        ((1, 3, 4), 'first capacity must be two'),
        ((3, 3, 4), 'first capacity must be two'),
        ((2, 4), 'capacity tuple of three integers'),
        ((2, 3.0, 4), 'capacity tuple of three integers'),
        ((2, 1, 4), 'nondecreasing remaining capacities within universe'),
        ((2, 4, 3), 'nondecreasing remaining capacities within universe'),
        ((2, 3, 5), 'nondecreasing remaining capacities within universe'),
    ]
    for caps, reason in cases:
        try:
            solve(4, (1,2,3), (1,4,2), caps)
        except RuntimeError as error:
            require(str(error) == 'Verification failed: ' + reason,
                    'capacity fixture failed at intended predicate')
        else:
            raise RuntimeError('Verification failed: unsupported capacity accepted')
    print('capacity controls: 2 valid, 7 unsupported cases rejected')

def translation_pair_tests(n, cell):
    # Small independent oracle: enumerate both levels inside each child directly.
    def translate(mask, d):
        return sum(1 << (i ^ d) for i in range(n) if mask >> i & 1)
    def partitions_on(mask):
        points = [i for i in range(n) if mask >> i & 1]
        return [tuple(sum(1 << points[i] for i in range(len(points))
                          if block >> i & 1) for block in p)
                for p in brute_partitions(len(points))]
    def direct_H(mask):
        parts = partitions_on(mask)
        out = {}
        for p, q in product(parts, repeat=2):
            if refines(p, q):
                key = len(p), len(q)
                val = sum(cell[z] for z in p + q)
                out[key] = max(out.get(key, -1), val)
        return out
    whole = (1 << n) - 1
    count = overlap = 0
    for A in range(1, whole, 2):
        C = whole ^ A
        x = min(translate(A, d) for d in range(n))
        y = min(translate(C, d) for d in range(n))
        dx = next(d for d in range(n) if translate(x, d) == A)
        dy = next(d for d in range(n) if translate(y, d) == C)
        require(translate(x, dx) & translate(y, dy) == 0 and
                translate(x, dx) | translate(y, dy) == whole,
                'separately translated children form actual split')
        require(direct_H(A) == direct_H(x) and direct_H(C) == direct_H(y),
                'independent child nested values preserved by translation')
        count += 1
        overlap += bool(x & y)
    require(count == 7 and overlap == 7, 'all seven small root pairs overlap after canonicalization')
    print('canonical child controls:', count, 'actual splits,', overlap,
          'overlapping canonical pairs; all nested values agree')

def small_tests():
    capacity_boundary_tests()
    for n,qs,ws,caps in [(4,(1,2,3),(1,4,2),(2,3,4)),(4,(1,2,3),(3,3,1),(2,4,4))]:
        x=solve(n,qs,ws,caps); cell=x['cell'];parts=list(brute_partitions(n));pmax=[max(sum(cell[s] for s in p) for p in parts if len(p)==k) for k in range(1,n+1)]; require(x['P'][1:]==pmax, 'small-instance single-stage optima')
        translation_pair_tests(n, cell)
        vals={};bb=-1
        for p,q,r in product(parts,repeat=3):
            if len(p)>caps[0] or len(q)>caps[1] or len(r)>caps[2] or not refines(p,q) or not refines(q,r):continue
            budget=(len(p),len(q),len(r));value=sum(cell[s] for z in (p,q,r) for s in z);vals[budget]=max(vals.get(budget,-1),value)
            if isbinary(p,q) and isbinary(q,r):bb=max(bb,value)
        require(vals==x['vals'], 'small-instance all nested optima')
        # Unconstrained binary is maximized separately, without the smaller test global cap.
        unrestricted=max(sum(cell[s] for z in (p,q,r) for s in z) for p,q,r in product(parts,repeat=3) if len(p)<=2 and isbinary(p,q) and isbinary(q,r))
        require(unrestricted==x['binary'][3] and bb<=unrestricted, 'small-instance binary maxima')
        # Brute force traces also checked by direct fractional expression, not the scaled DP formula.
        for s in range(1,1<<n):
            direct=Fraction(sum(w*sum((-1)**((q&i).bit_count()%2) for i in range(n) if s>>i&1)**2 for q,w in zip(qs,ws)),n*s.bit_count());require(direct==Fraction(cell[s],x['scale']), 'small-instance exact fractional trace')
    print('small-instance distinct-weight and tied-weight restricted-growth triple enumeration passed')

def trace(p):
    return sum((Fraction(sum(w*sum((-1)**((q&i).bit_count()%2) for i in range(16) if s>>i&1)**2 for q,w in zip(Q,W)),16*s.bit_count()) for s in p),Fraction(0))
def check_partition(blocks, k):
    """Verify exact count, intended 16-point universe, disjointness and union."""
    universe = (1 << 16) - 1
    require(len(blocks) == k, 'witness exact cell count')
    require(all(isinstance(a, int) and 0 < a <= universe for a in blocks),
            'witness masks inside intended universe')
    union = 0
    for a in blocks:
        require((union & a) == 0, 'witness disjoint blocks')
        union |= a
    require(union == universe, 'witness union equals intended universe')

def partition_boundary_tests():
    # Valid two cells; each failing fixture isolates a distinct precondition.
    check_partition((1, 65534), 2)
    cases = [
        ((1 << 16, 65534), 2, 'witness masks inside intended universe'),
        ((0, 65535), 2, 'witness masks inside intended universe'),
        ((-1, 65535), 2, 'witness masks inside intended universe'),
        ((1, 65535), 2, 'witness disjoint blocks'),
        ((1, 65532), 2, 'witness union equals intended universe'),
        ((65535,), 2, 'witness exact cell count'),
    ]
    for masks, k, reason in cases:
        try:
            check_partition(masks, k)
        except RuntimeError as error:
            require(str(error) == 'Verification failed: ' + reason,
                    'boundary fixture failed at intended predicate')
        else:
            raise RuntimeError('Verification failed: invalid partition accepted')
    print('partition universe controls: 1 valid and 6 invalid cases passed')

def check_witnesses():
    partition_boundary_tests()
    witnesses=[((43605,21930),(10305,33300,5250,16680),(65,10240,20,33280,130,5120,40,16640)),((60285,5250),(10305,33300,16680,5250),(65,10240,20,33280,40,16640,130,5120))]
    for p,q,r in witnesses:
        for blocks,k in zip((p,q,r),(2,4,8)):
            check_partition(blocks, k)
        require(refines(p,q) and refines(q,r), 'witness nested refinement')
        require(tuple(trace(z) for z in (p,q,r))==(2,6,9), 'witness trace triple')
    require(isbinary(witnesses[0][0],witnesses[0][1]) and isbinary(witnesses[0][1],witnesses[0][2]), 'binary witness branching')
    require(not isbinary(witnesses[1][0],witnesses[1][1]), 'unrestricted witness branching')
    for masks,expected in [((1,10,9),(3,6,8)),((1,7,9),(3,5,9)),((7,9,1),(2,6,9))]:
        partitions=[]
        for t in (1,2,3):
            d={}
            for x in range(16):
                k=tuple((q&x).bit_count()%2 for q in masks[:t]);d[k]=d.get(k,0)|(1<<x)
            blocks = tuple(d.values())
            check_partition(blocks, 2**t)
            partitions.append(blocks)
        require(tuple(trace(z) for z in partitions)==expected, 'parity witness trace triple')
    print('two explicit witnesses and all three parity strategies checked using exact fractions')

def randomization_controls():
    # Exact finite mixture at theta=0. The weighted derivatives for each label
    # are probability masses times the unscaled character mean; multiplying
    # their squares by w_q yields the trace without irrational square roots.
    def mixture(strategies):
        mass = {}
        numerator = {}
        for prob, labels in strategies:
            for x, label in enumerate(labels):
                p = prob / 16
                mass[label] = mass.get(label, Fraction(0)) + p
                sums = numerator.setdefault(label, [Fraction(0)] * len(Q))
                for i,q in enumerate(Q):
                    sums[i] += p * (-1)**((q & x).bit_count() % 2)
        require(sum(mass.values()) == 1, 'mixture total mass')
        return sum((sum(w*z*z for w,z in zip(W,numerator[label]))/p
                    for label,p in mass.items()),Fraction(0))
    # Distinct partitions sharing a cell: the physical cell identity alone has
    # exactly the same Fisher trace as recording the randomized strategy index.
    P = (255, 3840, 61440)
    T = (255, 13056, 52224)
    check_partition(P,3);check_partition(T,3)
    probs = (Fraction(1,3),Fraction(2,3))
    labels = [tuple(next(cell for cell in part if cell >> x & 1)
                    for x in range(16)) for part in (P,T)]
    recorded = mixture([(p,tuple((i,y) for y in lab))
                        for i,(p,lab) in enumerate(zip(probs,labels))])
    cell_only = mixture(list(zip(probs,labels)))
    expected = sum((p*trace(part) for p,part in zip(probs,(P,T))),Fraction(0))
    require(recorded == cell_only == expected, 'cell-valued suppression preserves trace')
    # A fair independent coin reverses the labels of one parity report.
    # The recorded coin preserves trace 3, whereas the unrecorded bit is uniform
    # for every x and every theta, so its Fisher trace is zero.
    a = tuple(x & 1 for x in range(16))
    b = tuple(1-y for y in a)
    p = Fraction(1,2)
    kept = mixture([(p,tuple((0,y) for y in a)),(p,tuple((1,y) for y in b))])
    hidden = mixture([(p,a),(p,b)])
    require(kept == 3 and hidden == 0, 'coincident labels can strictly lose Fisher trace')
    print('randomization controls: cell-only trace preserved; flipped labels 3 -> 0')

def main():
    start=perf_counter();small_tests();check_witnesses();randomization_controls();x=solve(16,Q,W,(2,4,8));D=x['scale']
    require((x['orbit_reps'], x['root_pair_orbits']) == (4335,4334), 'full-scale orbit counts')
    require((x['P'][2],x['P'][4],x['P'][8])==(3*D,6*D,9*D), 'main single-stage optima')
    require(x['binary'][3]==x['balanced'][3]==17*D, 'binary and balanced maxima')
    require(max(x['vals'].values())==x['vals'][2,4,8]==17*D, 'global cumulative maximum')
    # Independent exact 44-entry expected table from full non-orbit C++ replay.
    expected={(1, 1, 1): 0, (1, 1, 2): 34594560, (1, 1, 3): 51891840, (1, 1, 4): 69189120, (1, 1, 5): 77837760, (1, 1, 6): 86486400, (1, 1, 7): 95135040, (1, 1, 8): 103783680, (1, 2, 2): 69189120, (1, 2, 3): 86486400, (1, 2, 4): 103783680, (1, 2, 5): 110990880, (1, 2, 6): 121080960, (1, 2, 7): 128288160, (1, 2, 8): 138378240, (1, 3, 3): 103783680, (1, 3, 4): 121080960, (1, 3, 5): 128288160, (1, 3, 6): 138378240, (1, 3, 7): 144144000, (1, 3, 8): 152792640, (1, 4, 4): 138378240, (1, 4, 5): 147026880, (1, 4, 6): 155675520, (1, 4, 7): 164324160, (1, 4, 8): 172972800, (2, 2, 2): 103783680, (2, 2, 3): 121080960, (2, 2, 4): 138378240, (2, 2, 5): 145585440, (2, 2, 6): 155675520, (2, 2, 7): 162882720, (2, 2, 8): 172972800, (2, 3, 3): 138378240, (2, 3, 4): 155675520, (2, 3, 5): 162882720, (2, 3, 6): 172972800, (2, 3, 7): 178738560, (2, 3, 8): 184504320, (2, 4, 4): 172972800, (2, 4, 5): 178738560, (2, 4, 6): 184504320, (2, 4, 7): 190270080, (2, 4, 8): 196035840}
    require(x['vals']==expected and len(expected)==44, 'complete 44-entry expected table')
    print('scale',D,'nonempty orbit representatives',x['orbit_reps'],'first-pair orbit keys',x['root_pair_orbits'])
    print('44 exact budget optima match embedded table from separate C++ enumeration (C++ not executed here)')
    print('separate 3 6 9; full balanced 17; unconstrained binary 17; unrestricted nested global capacities 17')
    print('PASS seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
