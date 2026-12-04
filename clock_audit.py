"""Exact conic leakage-envelope worst case under ordered timestamp errors."""
from fractions import Fraction as Q
from itertools import combinations
import argparse
import json


def area(t, u, K):
    if not K:
        return (t[-1]-t[0])*min(u)
    v=[min(y+K*abs(x-s) for s,y in zip(t,u)) for x in t]
    return sum((K*(b-a)**2/4+(x+y)*(b-a)/2-(x-y)**2/(4*K)
                for a,b,x,y in zip(t,t[1:],v,v[1:])),Q(0))


def intersection(rows, n):
    m=[list(a)+[c] for a,c in rows]
    for j in range(n):
        pivot=next((i for i in range(j,n) if m[i][j]),None)
        if pivot is None:
            return None
        m[j],m[pivot]=m[pivot],m[j]
        a=m[j][j]
        m[j]=[x/a for x in m[j]]
        for i in range(n):
            if i!=j and m[i][j]:
                a=m[i][j]
                m[i]=[x-a*y for x,y in zip(m[i],m[j])]
    return tuple(row[-1] for row in m)


def audit(times, limits, slope, radius):
    t,u=tuple(map(Q,times)),tuple(map(Q,limits))
    K,d=Q(slope),Q(radius)
    if not 2<=len(t)<=7 or len(u)!=len(t) or t[0]!=0 or t[-1]<=0:
        raise ValueError("use 2 to 7 records with endpoints 0 and positive horizon")
    if any(a>b for a,b in zip(t,t[1:])) or min(*u,K,d)<0:
        raise ValueError("times must be ordered and limits, slope and radius nonnegative")
    T,n=t[-1],len(t)-2

    def diff(i,j):
        a=tuple(Q((j==k)-(i==k)) for k in range(1,n+1))
        c=(T if j==n+1 else 0)-(T if i==n+1 else 0)
        return a,c

    def plus(rows,i,j,rhs):
        a,c=diff(i,j)
        rows.append((a,rhs-c))

    def maximize(relaxed):
        if not n or not K or not d:
            return dict(mass=area(t,u,K),times=t,candidates=1)
        bounds=[]
        for i in range(n+1):
            plus(bounds,i+1,i,0)
        if relaxed:
            for i in range(n+1):
                dr=d if i in (0,n) else 2*d
                h=t[i+1]-t[i]
                plus(bounds,i,i+1,h+dr)
                plus(bounds,i+1,i,-max(0,h-dr))
        else:
            for i in range(1,n+1):
                plus(bounds,0,i,t[i]+d)
                plus(bounds,i,0,-t[i]+d)

        planes=list(bounds)
        for i,j in combinations(range(n+2),2):
            if u[i]!=u[j] and (i,j)!=(0,n+1):
                plus(planes,i,j,abs(u[j]-u[i])/K)
        planes=list(dict.fromkeys(planes))
        seen=set()
        best=(area(t,u,K),t)
        for rows in combinations(planes,n):
            x=intersection(rows,n)
            if x is None or x in seen or any(sum(a*b for a,b in zip(row,x))>c for row,c in bounds):
                continue
            seen.add(x)
            v=(Q(0),*x,T)
            value=area(v,u,K)
            if value>best[0]:
                best=value,v
        return dict(mass=best[0],times=best[1],candidates=len(seen))

    return dict(nominal=area(t,u,K),timestamp=maximize(False),gap_relaxation=maximize(True))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("path")
    args=p.parse_args()
    try:
        with open(args.path,encoding="utf-8") as f:
            print(json.dumps(audit(**json.load(f,parse_float=Q)),default=str,indent=2))
    except (ValueError,TypeError,OSError,KeyError,ZeroDivisionError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
