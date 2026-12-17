"""Finite diagnostics. Exhaustive syndrome checks are not used by the construction."""
import construct as C
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter
from math import ceil
if not __debug__:
    raise RuntimeError("enable assertions")


def graph(n, edges):
    A=[0]*n
    for i,j in edges:
        A[i]|=1<<j
        A[j]|=1<<i
    return A


def physical(A,u):
    # Direct local changes of basis on the signed vector. No Gaussian elimination.
    n=len(A)
    phase=[]
    for s in range(1<<n):
        phase.append(C.sign(sum((s&r).bit_count() for i,r in enumerate(A)
                               if s>>i&1)//2 & 1))
    flips=0
    for i,x in enumerate(u):
        if x==2:
            continue
        flips|=1<<i
        for a in range(1<<n):
            b=a^(1<<i)
            if a<b:
                y=phase[b] if x==1 else -1j*phase[b]
                phase[a],phase[b]=phase[a]+y,phase[a]-y
    supp={i for i,p in enumerate(phase) if p}
    assert supp
    diffs={a^b for a in supp for b in supp}
    return [w for w in range(1,1<<n) if w&flips not in diffs]


def check(A,k,h,verbose=False):
    P=C.build(A,k,1,h)
    if P is None:
        return False
    assert sum(P.values())==1 and min(P.values())>0
    mass=Counter()
    for u,p in P.items():
        H=physical(A,u)
        assert H==C.rejection(A,u)
        for w in H:
            mass[w]+=p
    gap=min(mass[w] for w in range(1,1<<len(A)))
    assert gap>=F(1,2)+F(1,10*(4*8**k)**h)
    if verbose:
        print("n,k,h",len(A),k,h,"settings",len(P),"gap",gap)
    return True


def graphs():
    assert 4**40*9**100>2*3**40*10**100
    tot=Counter()
    for n in range(2,5):
        edges=list(combinations(range(n),2))
        for subset in product(range(2),repeat=len(edges)):
            A=graph(n,[e for e,i in zip(edges,subset) if i])
            for k in range(1,n+1):
                tot[check(A,k,2)]+=1
            assert check(A,n,1)
    print("all labelled graphs n=2..4 at k=1..n, h=2: eligible",tot[True],"ineligible",tot[False])
    assert not check([2,1],1,1)
    # Clique via weight-two sums (rule 1 stalls). Two components.
    A=graph(5,combinations(range(5),2))
    assert not C.pivots(A,2,1) and len(C.pivots(A,2,2))==4
    assert check(A,2,1,True)
    assert check(graph(6,[(0,1),(1,2),(3,4),(4,5)]),1,0,True)
    # Subdivision of a triangle, high-degree centre with four leaves,
    # and path requiring two rounds of the degree rule.
    assert check(graph(6,[(i,(i+1)%6) for i in range(6)]),3,1,True)
    assert check(graph(5,[(0,i) for i in range(1,5)]),2,1,True)
    path=graph(6,[(i,i+1) for i in range(5)])
    assert not check(path,2,1)
    assert check(path,2,2,True)

def codes():
    for a in range(1,9):
        f=C.modulus(a)
        for i in range(1,1<<a):
            assert {C.mul(i,j,f) for j in range(1<<a)}==set(range(1<<a))
    D=9
    eps=F(4,5)
    a,d=C.parameters(D,eps)
    assert a==3
    for shortcut in (True,False):
        B=C.inner(a,d,shortcut)
        assert max(abs(sum(C.sign(v&z) for z in B)) for v in range(1,1<<a))<=d*len(B)
        L=Counter(C.columns(D,a,B))
        bias=max(F(abs(sum(C.sign(x&w)*p for x,p in L.items())),L.total()) for w in range(1,1<<D))
        assert bias<eps
        print("field order",1<<a,"inner length",len(B),"max absolute bias",bias)
    # Drive primary through polynomial evaluation instead of the cube.
    A=graph(5,[(0,1),(1,2),(2,3),(3,4),(4,0)])
    p=C.primary(A,F(1,8))
    mass=Counter()
    for u,m in p.items():
        for w in physical(A,u):
            mass[w]+=m
    assert min(mass[w] for w in range(1,32))>=F(7,16)
    print("evaluation branch on 5-cycle: primary baseline passed")


def verify_list(A,P,target):
    assert P and all(type(x)==F and x>0 for x in P.values()) and sum(P.values())==1
    mass=Counter()
    for u,p in P.items():
        assert len(u)==len(A) and all(i in (1,2,3) for i in u)
        for w in physical(A,u):
            mass[w]+=p
    assert all(mass[w]>=target for w in range(1,1<<len(A)))


def controls():
    A=[2,1]
    P=C.build(A,2,1,1)
    target=F(1,2)+F(1,10*(4*8**2))
    verify_list(A,P,target)
    for wrong in (dict.fromkeys([(1,2),(2,1)],F(1,2)), {(2,2):F(1)},
                  {(1,3):F(2)}, {(0,2):F(1)}, {(1,2,3):F(1)}):
        try:
            verify_list(A,wrong,target)
        except AssertionError:
            continue
        raise RuntimeError("accepted bad protocol")
    print("rejected five bad protocols, including the exact half-gap boundary")


def pivots():
    # Explicitly enumerate annihilators and independently check the
    # bonus system by counting all solutions on small graphs.
    tests=0
    for A in ([2,1],[6,5,3],[14,1,1,1],[2,5,10,4],[14,13,11,7]):
        n=len(A)
        for k in range(1,n+1):
            data=[C.local(A,x) for x in range(1<<n)]
            for mode in (1,2):
                I=C.pivots(A,k,mode)
                v=sum(1<<i for i in I)
                L=[y for y,p in enumerate(data) if (mode==2 or y.bit_count()==1)
                   and sum(bool(x) for x in p)<=k]
                for w in range(1,1<<n):
                    Y=[y for y in L if C.sign(w&y)<0]
                    tests+=1
                    if not Y:
                        assert w & ~v
                    for y in Y:
                        supp=[i for i,z in enumerate(data[y]) if z]
                        b=sum(C.sign(w&x)==1 and all(p[i] in (0,data[y][i]) for i in supp)
                              for x,p in enumerate(data))
                        assert b*2**len(supp)>=2**n
    print(tests,"syndrome checks of pivots and compatible-extension counts")


if __name__=='__main__':
    codes()
    graphs()
    controls()
    pivots()
