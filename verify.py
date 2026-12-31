"""Exact finite-graph experiment. Standalone Python 3, no package required."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from random import Random
from math import isqrt

def solve(a, b):
    cells=[list(map(Q,r))+list(map(Q,t)) for r,t in zip(a,b)]
    for i in range(len(cells)):
        if not cells[i][i]:
            j=next(k for k in range(i+1,len(cells)) if cells[k][i])
            cells[i],cells[j]=cells[j],cells[i]
        d=cells[i][i]
        cells[i]=[v/d for v in cells[i]]
        for j,r in enumerate(cells):
            if j!=i and r[i]:
                cells[j]=[x-r[i]*y for x,y in zip(r,cells[i])]
    return [r[len(a):] for r in cells]


def inclusion_sums(n, weights, e, f):
    """Return sums for the four inclusion patterns, scaled by all denominators."""
    data=[]
    for g in sorted(weights):
        x=Q(weights[g])
        mask=1 if g==e else 2 if g==f else 0
        data.append((*g,x.numerator,x.denominator,mask))
    @lru_cache(None)
    def visit(i, parts):
        if i==len(data):
            return 1,0,0,0
        a,b,p,q,mask=data[i]
        z=visit(i+1,parts)
        if parts[a]==parts[b] or p==0:
            return tuple(q*r for r in z)
        small,large=sorted((parts[a],parts[b]))
        child=tuple(small if r==large else r for r in parts)
        w=visit(i+1,child)
        return tuple(q*z[j]+p*w[j^mask] for j in range(4))
    out=visit(0,tuple(range(n)))
    visit.cache_clear()
    return out

def negative_cov(n, weights, e, f):
    a,b,c,d=inclusion_sums(n,weights,e,f)
    return Q(b*c-a*d,(a+b+c+d)**2)

def forest_and_resolvent(n,ec,f,t):
    e=(0,1)
    weights={g:c/t for g,c in ec.items()}
    true=negative_cov(n,weights,e,f)/ec[e]/ec[f]
    em=range(n-1)
    L=[[0]*(n-1) for i in em]
    for (a,b),c in ec.items():
        L[b-1][b-1]+=c
        if a:
            L[a-1][a-1]+=c
            L[b-1][a-1]-=c
            L[a-1][b-1]-=c
    K=[[0]*n]+[[0]+r for r in solve(L,[[i==j for j in em] for i in em])]
    pairs=list(combinations(range(n),2))
    idx={g:i for i,g in enumerate(pairs)}
    A=[];B=[]
    for pair in pairs:
        p=[row[pair[0]]+row[pair[1]] for row in K]
        B.append([(p[f[0]]-p[f[1]])**2])
        row=[int(g==pair) for g in pairs]
        for g,c in ec.items():
            i,j=g
            v=t*c*(p[i]-p[j])**2/2
            row[idx[g]]-=v
            if i:row[idx[0,i]]-=v
            row[idx[0,j]]-=v
        A.append(row)
    w=solve(A,B)[idx[e]][0]
    def apply_t(z):
        return [z[i]-sum(a*zz for a,zz in zip(row,z) if a) for i,row in enumerate(A)]
    z=[r[0] for r in B]
    poly=z[idx[e]]
    for _ in range(n-2):
        z=apply_t(z)
        poly+=z[idx[e]]
    assert 0<=poly<=w
    assert (true==0)==(w==0)
    if w:
        assert true>0 and abs(true-w)<w/5
    return true,w,poly

def edges(k):
    # consecutive pairs joined by K2,2. Marks are the first and last intra-pair edges
    return [(2*i+a,2*i+b+2) for i in range(k-1) for a in range(2) for b in range(2)]+[(0,1),(2*k-2,2*k-1)]

def cases(t):
    l=Q(1,2)
    yield 'path articulation',5,{(0,1):l,(1,2):l,(0,2):l,(2,3):l,(3,4):l,(2,4):l},(3,4)
    yield 'adjacent',3,{(0,1):l,(1,2):l,(0,2):l},(0,2)
    yield 'all-equal K4',4,dict.fromkeys(edges(2),Q(1)),(2,3)
    yield 'asymmetric K4',4,dict(zip(edges(2),[l,1,l,l,l,l])),(2,3)
    for k in (3,4,5):
        yield f'K22 chain {k} pairs',2*k,dict.fromkeys(edges(k),Q(1)),(2*k-2,2*k-1)
    h=dict.fromkeys(edges(4),l)
    h[0,2]=l+t
    h[0,5]=t
    h[1,7]=t**1
    yield 'weak shortcuts',8,h,(6,7)
    h={(0,1):l,(1,2):1,(2,3):l,(3,4):1,(4,5):l,(5,6):1,(0,6):t}
    yield 'disappearing cycle',7,h,(4,5)
    h=dict.fromkeys(edges(4),l)
    h[4,6]=l+t
    h[0,7]=Q(1,isqrt(int(1/t)))
    yield 'near-cancellation',8,h,(6,7)
    base=dict.fromkeys(edges(4),Q(10))
    base[1,2]=t**(-2)
    base[2,4]=t**(-3)
    base[3,7]=t**3
    base[0,6]=t**2
    yield 'separated scales',8,base,(6,7)

def layers(k, u, side):
    ec={(0,1):Q(4),(2*k,2*k+1):Q(4)}
    f=(2*k,2*k+1)
    for i in range(k):
        x=2*i
        y=x+1
        middle=2*(k+1)+i
        for col in (0,1):
            z=x+2+col
            ec[x,z]=Q(8*k)
            val=Q(2)+(u if col==0 else 0)
            if col==side:
                ec[y,middle]=ec[z,middle]=2*val
            else:
                ec[y,z]=val
    return 3*k+2,ec,f

def transfer(k,u,side):
    t=u*u
    a=b=Q(8*k)
    c,d=2+u,Q(2)
    if side==0:
        c/=1+t/(4*c)
    else:
        d/=1+t/(4*d)
    A,B,C,D=[x/t for x in (a,b,c,d)]
    P=(1+A+B)*(1+C+D)
    R=A*B*(1+C+D)+C*D*(1+A+B)
    S=1+A+B+C+D
    T=(A+C)*(B+D)
    det=P*T-R*S
    polynomial=(a*d-b*c)**2+t*(a*a*d+a*d*d+b*b*c+b*c*c)+t*t*(a*d+b*c)
    assert t**4*det==polynomial
    sep,conn=1,4/t
    for _ in range(k):
        sep,conn=sep*P+conn*S,sep*R+conn*T
    Z=sep*(1+4/t)+conn
    return det**k/(t*t*Z*Z)

def check_examples():
    count=0
    for power in (2,4,6):
        t=Q(1,10**power)
        for name,n,ec,f in cases(t):
            forest_and_resolvent(n,ec,f,t)
            count+=1
    print('base tests',count,flush=True)
    k5={(0,1):Q(1),(2,3):Q(1),(0,2):Q(1,2),(1,2):Q(1),
        (1,3):Q(1),(0,4):Q(1),(3,4):Q(1)}
    for u in (Q(1,10000),Q(1,100000)):
        ec=dict(k5)
        ec[0,2]+=u
        h,w,p=forest_and_resolvent(5,ec,(2,3),u*u)
        for v in (w,p):
            assert abs((h/v-1)/u-Q(1,5))<100*u
        print('five-vertex coefficient',str(u),float((h/w-1)/u),flush=True)
    for k in (1,2,3):
        for u in (Q(1,1000),Q(1,10000)):
            vals=[]
            for side in (0,1):
                n,ec,f=layers(k,u,side)
                h,w,p=forest_and_resolvent(n,ec,f,u*u)
                assert h==transfer(k,u,side)
                vals.append((h,w,p))
            (hl,wl,pl),(hr,wr,pr)=vals
            assert abs((hr/hl-1)/k/u-Q(k,5*k+1))<10*u
            assert abs(wr/wl-1)<10*k*u*u
            assert abs(pr/pl-1)<10*k*u*u
            print('chain',k,str(u),float((hr/hl-1)/k/u),float((wr/wl-1)/k/u**2),flush=True)

def stress_sign():
    rng=Random(261202155)
    count=0
    # Mark two disjoint edges on a cycle. Add chords and vary activity scales.
    for n in range(5,9):
        ring={(0,n-1)}|{(i,i+1) for i in range(n-1)}
        chords=sorted(set(combinations(range(n),2))-ring)
        for trial in range(128):
            chosen=sorted(ring|set(rng.sample(chords,rng.randint(0,min(7,len(chords))))))
            common=rng.choice((Q(1,10),Q(1),Q(10),Q(100)))
            weights={}
            for edge in chosen:
                w=rng.choice((Q(1),Q(1,10**12),Q(10**12),Q(1,1000),Q(1000)))
                weights[edge]=common*w
            i=rng.randint(2,n-2)
            assert negative_cov(n,weights,(0,1),(i,i+1))>0
            count+=1
    print('strict sign checks on weighted cycles with chords',count)

def forest_counts(n, conductances):
    """Independent tree and two-component sums, by edge deletion/contraction."""
    data = sorted((i, j, Q(c)) for (i, j), c in conductances.items())

    @lru_cache(None)
    def visit(k, components):
        if k == len(data):
            count = len(set(components))
            return Q(count == 1), Q(count == 2)
        i, j, c = data[k]
        z1, z2 = visit(k + 1, components)
        if components[i] == components[j]:
            return z1, z2
        lo, hi = sorted((components[i], components[j]))
        merged = tuple(lo if v == hi else v for v in components)
        y1, y2 = visit(k + 1, merged)
        return z1 + c * y1, z2 + c * y2

    result = visit(0, tuple(range(n)))
    visit.cache_clear()
    return result

def check_resistance_moment(n, ec):
    """Check the identity and cut inequality of Lemma 3.2 for each choice of root."""
    tree, two = forest_counts(n, ec)
    cut = min(sum(c for (i, j), c in ec.items()
                  if ((mask >> i) ^ (mask >> j)) & 1)
              for mask in range(2, 1 << n, 2))
    assert two * cut <= (n - 1) * tree
    L = [[Q(0) for j in range(n)] for i in range(n)]
    for (i, j), c in ec.items():
        L[i][i] += c
        L[j][j] += c
        L[i][j] -= c
        L[j][i] -= c
    em = list(range(1, n))
    mat = solve([r[1:] for r in L[1:]], [[i == j for j in em] for i in em])
    K = [[Q(0)] * n] + [[Q(0)] + row for row in mat]
    R = [[K[i][i] + K[j][j] - 2*K[i][j] for j in range(n)] for i in range(n)]
    assert sum(c * R[i][j] for (i, j), c in ec.items()) == n - 1
    for root in range(n):
        val = sum(c * (R[i][j]**2 + 3*(R[i][root] - R[j][root])**2)
                  for (i, j), c in ec.items())
        assert val * tree == 4 * two
    return cut, max(map(max, R))

def extra_checks():
    count = roots = 0
    for name, n, ec, f in cases(Q(1, 10000)):
        check_resistance_moment(n, ec)
        count += 1
        roots += n
    for k in (1, 2, 3):
        for side in (0, 1):
            n, ec, f = layers(k, Q(1, 1000), side)
            cut, diameter = check_resistance_moment(n, ec)
            assert 2 <= cut <= 12 and Q(1, 12) <= diameter <= Q(7, 8)
            count += 1
            roots += n
    print('resistance-moment and minimum-cut checks', count, 'graphs,', roots, 'root choices')

if __name__=='__main__':
    extra_checks()
    check_examples()
    stress_sign()



