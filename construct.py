"""Reference construction for PC-90150. The asymptotic constants are very large."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil
from collections import Counter

if not __debug__:
    raise RuntimeError("enable assertions")


def sign(x):
    return 1-2*(x.bit_count() % 2)


def remainder(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length()-f.bit_length())
    return x


def modulus(a):
    for f in range(1 << a, 2 << a):
        if all(remainder(f, d) for d in range(2, 2 << (a//2))):
            return f
    raise ArithmeticError("missing field")


def mul(x,y,f):
    t = 0
    while y:
        if y&1:
            t ^= x
        x <<= 1
        y >>= 1
    return remainder(t,f)


def inner(a,delta,shortcut=True):
    length = ceil(16*(a+1)/delta**2)
    if shortcut and 1 << a <= length:
        # A shorter zero-bias inner code.
        return list(range(1<<a))
    r = 1+delta/2
    S = [0]*(1<<a)
    out = []
    for _ in range(length):
        def objective(z):
            total = 0
            for v in range(1,len(S)):
                power = S[v]+sign(v&z)
                total += r**power+r**(-power)
            return total
        x = min(range(1<<a), key=objective)
        out.append(x)
        for v in range(1,len(S)):
            S[v] += sign(v&x)
    assert max(map(abs,S)) < length*delta
    return out


def columns(D,a,inner_list):
    f = modulus(a)
    for x in range(1<<a):
        images=[]
        p=1
        for j in range(D):
            if j and not j%a:
                p=mul(x,p,f)
            images.append(mul(p,1<<(j%a),f))
        for z in inner_list:
            yield sum(((y&z).bit_count()%2)<<j for j,y in enumerate(images))


def parameters(D,eps):
    d=eps/2
    a=1
    while (1<<a)*d < (D+a-1)//a:
        a+=1
    return a,d


def local(A,x):
    # 0 identity, 1 X, 2 Z, 3 Y
    return tuple(((x>>i)&1)+2*((x&r).bit_count()%2) for i,r in enumerate(A))


def primary(A,eps):
    N=len(A)
    a,d=parameters(3*N,eps)
    counts=Counter()
    if 1<<(3*N) <= (1<<a)*min(1<<a,ceil(16*(a+1)/d**2)):
        # If shorter use the full cube. Aggregate redundant auxiliary bits.
        for x in range(1<<N):
            p=local(A,x)
            free=[i for i,b in enumerate(p) if not b]
            for q in product((1,2,3), repeat=len(free)):
                t=list(p)
                for i,b in zip(free,q):
                    t[i]=b
                counts[tuple(t)] += (4**(N-len(free))) << q.count(1)
        assert counts.total()==1<<(3*N)
    else:
        for z in columns(3*N,a,inner(a,d)):
            p=local(A,z&((1<<N)-1))
            counts[tuple(b or ((z>>(N+2*i))&3) or 1 for i,b in enumerate(p))]+=1
    size=counts.total()
    return {u:F(n,size) for u,n in counts.items()}


def subgraph(A,R):
    return [sum(((A[i]>>j)&1)<<h for h,j in enumerate(R)) for i in R]


def components(A):
    remain=set(range(len(A)))
    out=[]
    while remain:
        comp=[min(remain)]
        remain.remove(comp[0])
        for x in comp:
            nb=[j for j in sorted(remain) if (A[x]>>j)&1]
            remain.difference_update(nb)
            comp.extend(nb)
        out.append(sorted(comp))
    return out

def pivots(A,k,rule):
    piv={}
    for d in range(1,(1 if rule==1 else min(len(A),k))+1):
        for s in combinations(range(len(A)),d):
            w=sum(1<<i for i in s)
            if sum(bool(b) for b in local(A,w))>k:
                continue
            while w:
                i=(w&-w).bit_length()-1
                if i not in piv:
                    piv[i]=w
                    break
                w^=piv[i]
    return set(piv)


def rejection(A,u):
    n=len(A)
    C=[x for x in range(1,1<<n) if all(not t or t==b for t,b in zip(local(A,x),u))]
    return [w for w in range(1,1<<n) if any(sign(w&x)<0 for x in C)]


def greedy(A,m):
    data={u:rejection(A,u) for u in product((1,2,3),repeat=len(A))}
    weight=[0]+[1]*((1<<len(A))-1)
    for _ in range(100*m):
        u=max(data,key=lambda z:sum(weight[w] for w in data[z]))
        assert 3*sum(weight[w] for w in data[u])>=2*sum(weight)
        hit=set(data[u])
        weight=[v*(3 if w in hit else 4) for w,v in enumerate(weight)]
        yield u


def residual(A,m):
    counts=Counter()
    parts=components(A)
    streams=[greedy(subgraph(A,T),m) for T in parts]
    for _ in range(100*m):
        u=[2]*len(A)
        for T,stream in zip(parts,streams):
            for i,x in zip(T,next(stream)):
                u[i]=x
        counts[tuple(u)]+=1
    return {x:F(w,100*m) for x,w in counts.items()}

def build(A,k,b=1,h=1):
    """Rows of A are bit masks; return a dict of setting probabilities, or None."""
    n=len(A)
    assert n>=2 and k>=1 and b>=1 and h>=0
    assert all(0<=x<1<<n and not (x>>i)&1 for i,x in enumerate(A))
    assert all(((A[i]>>j)^(A[j]>>i))&1==0 for i,j in combinations(range(n),2))
    m=b*(n-1).bit_length()
    alpha=F(1,2*8**k)

    def solve(B,h):
        if all(len(T)<=m for T in components(B)):
            return residual(B,m),F(1,10)
        if h==0:
            return None
        for mode in (1,2):
            I=pivots(B,k,mode)
            if not I:
                continue
            R=[i for i in range(len(B)) if i not in I]
            child=solve(subgraph(B,R),h-1)
            if child is None:
                continue
            d,g=child
            out=Counter({u:p*(1-alpha) for u,p in primary(B,g*alpha).items()})
            for u,p in d.items():
                v=[2]*len(B)
                for i,e in zip(R,u):
                    v[i]=e
                out[tuple(v)]+=alpha*p
            assert sum(out.values())==1 and min(out.values())>0
            return dict(out),alpha*g/2
        return None
    z=solve(A,h)
    return z[0] if z else None
