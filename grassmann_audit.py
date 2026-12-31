"""Finite exact checks for the Grassmann identities. No third-party packages.
Use Python 3.10 or above. The script checks algebraic identities on selected inputs.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache

def as_grass(a):
    return a if isinstance(a, Grass) else Grass({0: a})

class Grass(dict):
    def __init__(self, d=None):
        if d is None: d={}
        super().__init__((k,v) for k,v in d.items() if v)
    def __add__(self,b):
        z=dict(self)
        for k,v in as_grass(b).items(): z[k]=z.get(k,0)+v
        return Grass(z)
    __radd__=__add__
    def __neg__(self): return Grass({k:-v for k,v in self.items()})
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __mul__(self,b):
        out={}
        b=as_grass(b)
        for i,x in self.items():
            for j,y in b.items():
                if i&j: continue
                k=i|j
                a=i
                s=0
                while a:
                    bit=a&-a
                    s+=(j&(bit-1)).bit_count()
                    a-=bit
                out[k]=out.get(k,0)+(-1 if s%2 else 1)*x*y
        return Grass(out)
    __rmul__=__mul__
    def diff(self,v):
        bit=1<<v
        return Grass({k^bit:w*(-1 if (k&(bit-1)).bit_count()%2 else 1)
                      for k,w in self.items() if k&bit})

def inverse(a):
    n=len(a)
    z=[[Q(x) for x in row]+[Q(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        p=z[i][i]
        assert p
        z[i]=[a/p for a in z[i]]
        for j in range(n):
            if j==i:continue
            q=z[j][i]
            z[j]=[a-q*b for a,b in zip(z[j],z[i])]
    return [row[n:] for row in z]

def run(N,c,t,marks):
    I=range(1,N)
    z=[Grass()]+[Grass({1<<(2*i-2):1}) for i in I]
    y=[Grass()]+[Grass({1<<(2*i-1):1}) for i in I]
    n=[a*b for a,b in zip(z,y)]
    def E(i,j): return (z[i]-z[j])*(y[i]-y[j])-t*n[i]*n[j]
    def A(i,j): return n[i]*y[j]-n[j]*y[i]
    def B(i,j): return n[j]*z[i]-n[i]*z[j]
    def S(i,j): return z[i]*y[j]-z[j]*y[i]
    def Y(i,j): return y[i]*y[j]
    def Z(i,j): return z[i]*z[j]
    def D(p,b,P,nonlinear=True):
        return sum(p[i]*(1-t*n[i] if nonlinear else 1)*P.diff(2*i-2+b) for i in I)
    def Cbar(p,F):
        return sum(w*(p[i]-p[j])*F(i,j) for (i,j),w in c.items())
    top=(1<<(2*(N-1)))-1
    density=as_grass(1)
    action=Grass()
    for i in I:density*=1+t*n[i]
    for (i,j),w in c.items():
        assert not E(i,j)*E(i,j)
        density*=1+w*E(i,j)
        action+=w*E(i,j)
    for i,j,k in combinations(range(N),3):
        assert E(i,j)*E(j,k)==E(i,j)*E(i,k)
    norm=density[top]
    def avg(P):return Q((P*density).get(top,0),norm)
    L=[[Q(0)]*N for i in range(N)]
    for (i,j),w in c.items():
        L[i][i]+=w
        L[j][j]+=w
        L[i][j]-=w
        L[j][i]-=w
    K=[[0]*N]+[[0]+r for r in inverse([r[1:] for r in L[1:]])]
    for i,j,k in combinations(I,3):
        T=[sum(F(a,b) for a,b in ((i,j),(j,k),(k,i))) for F in (A,B,Y,Z,S)]
        R=[[2*T[2],-T[4],Grass(),t*T[1],-t*T[0]],
           [-T[4],2*T[3],-t*T[0],Grass(),t*T[1]]]
        for b in range(2):
            for m,poly in enumerate(T):assert D([int(a in (i,j,k)) for a in range(N)],b,poly)==R[b][m]
    def linear_contraction(poly):
        out=Grass()
        for k,value in poly.items():
            bits=[b for b in range(2*N-2) if (k>>b)&1]
            assert len(bits)==3
            for i,j in combinations(range(3),2):
                a,b=bits[i],bits[j]
                if a%2==b%2: continue
                sign=(-1 if a%2 else 1)*(-1 if j-i==2 else 1)
                pair=K[a//2+1][b//2+1]*sign
                out+=Grass({k-(1<<a)-(1<<b):value*pair})
        return out
    checks=0
    for v,o in marks:
        Ef=E(v,o)
        def C(P):return avg(P*Ef)-avg(P)*avg(Ef)
        G=(1-t*n[o])*y[v]-(1-t*n[v])*y[o]
        Gb=(1-t*n[o])*z[v]-(1-t*n[v])*z[o]
        U0=S(o,v)
        if v and o:
            T=(G,Gb,Y(v,o),Z(v,o),U0)
            R=((2*t*T[2],-t*U0,Grass(),-Gb,G),(t*U0,-2*t*T[3],-G,Grass(),Gb))
            for b in range(2):
                for m,poly in enumerate(T):
                    assert D([int(a in (v,o)) for a in range(N)],b,poly)==R[b][m]
        assert all(C(z[i]*y[j])==C(z[j]*y[i]) for i,j in combinations(I,2))
        def H(i,j=0): return -C((z[i]+z[j])*(y[i]+y[j]))
        for x,k in combinations(range(N),2):
            p=[a+b for a,b in zip(K[x],K[k])]
            h=p[v]-p[o]
            zx=z[x]+z[k]
            yx=y[x]+y[k]
            Ap=Cbar(p,A)
            Bp=Cbar(p,B)
            tau=[Q(0)]*N
            for (i,j),w in c.items():
                tau[i]+=w*(p[i]-p[j])*(K[j][j]+K[i][j])
                tau[j]+=w*(p[j]-p[i])*(K[i][i]+K[i][j])
            assert linear_contraction(Ap)==-sum(tau[i]*y[i] for i in I)
            assert linear_contraction(Bp)==sum(tau[i]*z[i] for i in I)
            hatted=[sum(K[i][j]*tau[j] for j in I) for i in range(N)]
            assert C(D(hatted,1,Ap,False))==-C(D(hatted,0,Bp,False))
            assert D(p,0,action)==yx+t*Ap
            assert D(p,1,action)==-zx+t*Bp
            assert D(p,0,Ef)==h*G
            assert D(p,1,Ef)==-h*Gb
            assert avg(zx*G)==avg(D(p,1,G))+t*avg(Bp*G)
            TH=0
            quad=0
            for (i,j),w in c.items():
                a=w*(p[i]-p[j])**2
                TH+=a*(H(i)+H(j)+H(i,j))/2
                quad+=a*C(n[i]*n[j])
            ans=h*avg(zx*G)+t*TH+2*t*C(p[x]*n[x]+p[k]*n[k])
            ans+=t**2*(quad+C(Bp*Ap))-t*h*avg(Gb*Ap)
            assert H(x,k)==ans
            # Principal ordinary derivative of a complete current in an
            # independent direction. Test all independent singleton charges.
            for m in I:
                q=K[m]
                ans=C(q[x]*n[x]+q[k]*n[k])
                for (i,j),w in c.items():
                    a=w*(p[i]-p[j])*(q[i]-q[j])
                    ans-=a*C(n[i]+n[j]+z[i]*y[j])
                assert ans==C(D(q,1,Ap,False))
                assert -ans==C(D(q,0,Bp,False))
            checks+=1
    return checks

def test(N=4):
    vertices=range(N)
    indices=range(1,N)
    M=2*N-2
    slots=range(M)
    vertices_by_slot=[a//2+1 for a in slots]
    c={g:Q(i+3,2) for i,g in enumerate(combinations(vertices,2))}
    t=Q(1,100)
    L=[[Q(0)]*N for _ in vertices]
    for (i,j),w in c.items():
        L[i][i]+=w; L[j][j]+=w
        L[i][j]-=w; L[j][i]-=w
    K=[[0]*N]+[[0]+r for r in inverse([r[1:] for r in L[1:]])]
    def mon(m):return Grass({m:1})
    variables=[mon(1<<i) for i in slots]
    z=[Grass()]+variables[0::2]
    y=[Grass()]+variables[1::2]
    n=[a*b for a,b in zip(z,y)]
    def E(i,j):return (z[i]-z[j])*(y[i]-y[j])-t*n[i]*n[j]
    def A(i,j):return n[i]*y[j]-n[j]*y[i]
    def B(i,j):return n[j]*z[i]-n[i]*z[j]
    def S(i,j):return z[i]*y[j]-z[j]*y[i]
    def Y(i,j):return y[i]*y[j]
    def Z(i,j):return z[i]*z[j]
    def F(p,A): return sum(w*(p[i]-p[j])*A(i,j) for (i,j),w in c.items())
    def sign(a): return -1 if a%2 else 1
    def d(a,P,full=False):
        p=K[vertices_by_slot[a]]
        return sign(a)*sum(p[i]*(1-t*n[i] if full else 1)*P.diff(2*i-1-(a%2))
                           for i in indices)
    @lru_cache(None)
    def W0(m,inverse=False):
        if m==0: return mon(0)
        least=m&-m
        a=least.bit_length()-1
        rest=W0(m-least,inverse)
        return variables[a]*rest+(1 if inverse else -1)*d(a,rest)
    def W(P,inverse=False):
        return sum((v*W0(m,inverse) for m,v in P.items()),Grass())
    def homogeneous(P,k):return Grass({m:v for m,v in P.items() if m.bit_count()==k})
    def expect_function(density):
        top=(1<<M)-1
        norm=density[top]
        def f(P):
            return sum((Q(v*density.get(top^m,0)*(-1 if sum((m>>(k+1)).bit_count()
                          for k in slots if (top^m)&(1<<k))%2 else 1),norm)
                        for m,v in P.items()),Q(0))
        return f
    density=mon(0)
    gauss=mon(0)
    for i in indices:density*=1+t*n[i]
    for (i,j),w in c.items():
        density*=1+w*E(i,j)
        gauss*=1+w*(z[i]-z[j])*(y[i]-y[j])
    mu=expect_function(density)
    mu0=expect_function(gauss)
    v,o=1,2
    Ef=E(v,o)
    G=(1-t*n[o])*y[v]-(1-t*n[v])*y[o]
    Gb=(1-t*n[o])*z[v]-(1-t*n[v])*z[o]
    @lru_cache(None)
    def centered_monomial(m):
        R=mon(m)
        return mu(R*Ef)-mu(R)*mu(Ef)
    def C(P): return sum((v*centered_monomial(m) for m,v in P.items()),Q(0))
    for i,j in combinations(indices,2):assert mu0(z[i]*y[j])==K[i][j]
    tri=[sum(A0(i,j) for i,j in ((1,2),(2,3),(3,1))) for A0 in (A,B,Y,Z,S)]
    assert all(C(T)==0 for T in tri)
    algebra=integration=low_count=ext_linear_examples=0
    covector=[Q(0)]+[Q(i*i+2,3*i) for i in indices]
    for m in range(1<<M):
        R=mon(m); WR=W(R)
        assert W(WR,True)==R
        assert mu0(WR)==(1 if m==0 else 0)
        assert all(WR.diff(a)==W(R.diff(a)) for a in slots)
        for a in slots:
            p=K[vertices_by_slot[a]]
            new=variables[a]*R
            assert W(new)==variables[a]*WR-d(a,WR)
            assert d(a,WR)==W(d(a,R))
            algebra+=1
            for U in [tri[(m+a)%5],mon(0)]:
                P=WR*U
                current=F(p,A if a%2 else B)
                insertion=G if a%2 else Gb
                h=p[v]-p[o]
                E_a=C(d(a,P,True)-d(a,P))+sign(a)*t*C(current*P)-h*mu(insertion*P)
                assert C(variables[a]*P)-C(d(a,P))==E_a
                assert C(W(new)*U)==(-1)**m.bit_count()*C(WR*d(a,U))+E_a
                integration+=1
        for I in (F(covector,A),F(covector,B)):
            # Compute the coefficients by Wick inversion and independently by
            # Gaussian expectation and differentiation.
            result=W(WR*I,True)
            scalar=result.get(0,0)
            linear=homogeneous(result,1)
            assert mu0(WR*I)==scalar
            if m.bit_count() not in (1,3):assert scalar==0
            if m.bit_count() not in (0,2,4):assert not linear
            ext=sum(variables[a]*mu0(W(R.diff(a))*I) for a in slots)
            endpoints=(-1)**m.bit_count()*sum(variables[a]*mu0(WR*I.diff(a)) for a in slots)
            assert ext+endpoints==linear
            if m.bit_count()==4 and ext:
                assert not endpoints
                ext_linear_examples+=1
            low_count+=1
    assert ext_linear_examples>0
    print(dict(vertices=N,wick_identities=algebra,removals=integration,
               scalar_linear_decompositions=low_count,
               surviving_external_letters_at_length_4=ext_linear_examples))


if __name__=='__main__':
    a=run(4,{g:Q(2+i,3) for i,g in enumerate(combinations(range(4),2))},Q(2,5),[(1,2),(0,3)])
    b=run(5,{(0,1):1,(2,3):1,(0,2):Q(51,100),(1,2):1,
             (1,3):1,(0,4):1,(3,4):1},Q(1,10000),[(2,3),(1,0)])
    print(f'OK, {a+b} index/mark pairs, including grounded marks, Wick contraction charges and both mixed-current derivatives per singleton.')
    test(4)
    test(5)

