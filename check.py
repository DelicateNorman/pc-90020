"""Check the two PC-90020 witnesses. Python 3.12, python-flint 0.9.
This checks these construction families only. Geometry argument in proof.md.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from flint import arb as R, ctx
import json

ROOT = Path(__file__).resolve().parent
N = 300


def require(ok, where):
    if not ok:
        raise ValueError(where)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def scale(c,x):
    return tuple(c*a for a in x)


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def cross(u,v):
    a,b,c = u
    x,y,z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def length(x):
    return dot(x,x).sqrt()


def normalize(x):
    require(length(x) > 0, "zero vector")
    return scale(1/length(x),x)


def cycle(links, closed):
    # links maps a vertex to the next along an oriented link or loop.
    keys = set(links)
    targets = set(links.values())
    require(keys and len(targets)==len(keys), "branching link")
    if closed:
        require(keys == targets, "open link")
        start = min(keys)
    else:
        require(len(keys-targets)==1, "not a path")
        start = next(iter(keys-targets))
    v = start
    seen = set()
    while v not in seen and v in keys:
        seen.add(v)
        v = links[v]
    require(keys==seen and (v==start if closed else v not in keys), "disconnected link")


def topology(F):
    require(all(len(face)==3 and len(set(face))==3 and
                all(type(v) is int and 0<=v<N for v in face) for face in F), "face")
    require(len(set(tuple(sorted(face)) for face in F))==len(F), "repeated face")
    links = [dict() for _ in range(N)]
    for i,j,k in F:
        for u,v,w in ((i,j,k),(j,k,i),(k,i,j)):
            require(v not in links[u], "directed edge twice")
            links[u][v] = w
    edges = set()
    rim = {}
    for i,link in enumerate(links):
        for j in link:
            edges.add(tuple(sorted((i,j))))
            if i not in links[j]:
                require(i not in rim, "boundary degree")
                rim[i] = j
    require(set(rim)==set(rim.values()), "broken boundary")
    for i,link in enumerate(links):
        cycle(link,i not in rim)
    require(N-len(edges)+len(F)==0, "Euler characteristic")
    adj = defaultdict(set)
    for i,j in edges:
        adj[i].add(j)
        adj[j].add(i)
    seen = {0}
    stack = [0]
    while stack:
        add = adj[stack.pop()]-seen
        stack.extend(add)
        seen.update(add)
    require(len(seen)==N, "disconnected mesh")
    left = set(rim)
    loops = []
    while left:
        v = min(left)
        loop = []
        while v in left:
            loop.append(v)
            left.remove(v)
            v = rim[v]
        require(v==loop[0] and len(loop)>=3, "boundary loop")
        loops.append(loop)
    require(len(loops)==2, "number of boundary loops")
    return sorted(edges),rim,loops


def positions(sites, F, loops, kind):
    require(len(sites)==N and all(type(x) is int for row in sites for x in row), "sites")
    if kind=='disk':
        require(len(set(map(tuple,sites)))==N, "repeated lattice site")
        for i,j,k in F:
            a,b = sites[i]
            for u in (j,k):
                c,d = sites[u]
                require((c-a)**2+(c-a)*(d-b)+(d-b)**2==1, "lattice edge")
            c,d = sites[j]
            e,f = sites[k]
            require((c-e)**2+(c-e)*(d-f)+(d-f)**2==1, "third edge")
            require((c-a)*(f-b)-(d-b)*(e-a)==1, "orientation")
        return [(R(a)+R(b)/2,R(3).sqrt()*b/2,R(0)) for a,b in sites]
    require(kind=="cat", "mesh class")
    for i,(r,a,z) in enumerate(sites):
        t,j = divmod(i,20)
        require(r==sites[20*t][0]>0 and z==sites[20*t][2] and a==2*j+t, "ring")
        if t:
            require(z > sites[i-20][2], "height order")
    expect = []
    for i in range(280):
        j = i+1 if i%20<19 else i-19
        expect += [(i,j,i+20),(j,j+20,i+20)]
    require(sorted(map(tuple,F))==sorted(expect), "strip triangulation")
    require([set(p) for p in loops]==[set(range(20)),set(range(280,300))],"mouths")
    return [(R(r)*(R(a)/20).cos_pi()/10**9,R(r)*(R(a)/20).sin_pi()/10**9,
             R(z)/10**9) for r,a,z in sites]


def check(data,kind):
    require(data["kind"]==kind,"wrong family")
    F = data["faces"]
    edges,rim,loops = topology(F)
    x = positions(data["sites"],F,loops,kind)
    U = data["directors"]
    require(len(U)==N and all(len(u)==3 and all(type(a) is int for a in u)
                              for u in U), "director data")
    U = [normalize(tuple(map(R,u))) for u in U]
    if kind=='disk':
        for i in set(range(N))-set(rim):
            require(all(t==0 for t in data['directors'][i][:2]),"bulk normal")
    else:
        for i,j in combinations(range(N),2):
            r = sub(x[i],x[j])
            require(dot(r,r)>=1,"separation")
        for i,j in edges:
            r = sub(x[i],x[j])
            require(dot(r,r)<=R(173)**2/10000,"bond cap")

    lengths = [sum(length(sub(x[i],x[rim[i]])) for i in loop) for loop in loops]
    A = abs(lengths[1]-lengths[0])/sum(lengths)
    require(A>=R(3)/4 if kind=='disk' else A<=R(1)/4,"asymmetry")
    metrics = dict(edges=len(edges), faces=len(F), boundary=len(rim), A=A,
                   perimeter=sum(lengths))
    if kind=="cat":
        lo,hi = x[0][2],x[-1][2]
        require(hi-lo >= R(1)/2, "separating planes")
        mid = []
        for i in range(20,280):
            s = (x[i][2]-lo)/(hi-lo)
            if R(1)/4<=s<=R(3)/4:
                mid.append(R(data["sites"][i][0]))
            else:
                require(s<R(1)/4 or s>R(3)/4,"midpoint undecidable")
        require(mid,"empty waist")
        eta = sum(mid)/len(mid)/min(data["sites"][i][0] for i in (0,280))
        require(eta<=R(99)/100,"neck")
        metrics.update(separation=hi-lo,waist_count=len(mid),eta=eta)

    area = [R(0) for _ in x]
    grad = [(R(0),)*3 for _ in x]
    normals = grad.copy()
    for i,j,k in F:
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            u,v = sub(x[b],x[a]),sub(x[c],x[a])
            C = cross(u,v)
            cn = length(C)
            require(cn>0,"degenerate face")
            theta = R.atan2(cn,dot(u,v))
            normals[a] = sub(normals[a],scale(-theta/cn,C))
            halfcot = dot(u,v)/(2*cn)
            e = sub(x[b],x[c])
            piece = halfcot*dot(e,e)/4
            area[b] += piece
            area[c] += piece
            grad[b] = sub(grad[b],scale(-halfcot,e))
            grad[c] = sub(grad[c],scale(halfcot,e))
    bend = R(0)
    for i in set(range(N))-set(rim):
        require(area[i]>0,"dual area")
        bend += dot(grad[i],grad[i])/area[i]
    B = bend/(N-len(rim))
    if kind=="cat":
        require(B<=R(1)/100,"curvature")

    tilt = 2*sum(1-dot(U[i],normalize(n))**2 for i,n in enumerate(normals))
    E0 = 15*bend + 6*sum(lengths) + tilt
    E1 = R(0)
    for i,j in edges:
        t = dot(U[i],U[j])
        E0 += 2-6*t*t
        E1 -= 4*dot(cross(U[i],U[j]),normalize(sub(x[j],x[i])))*t
    metrics.update(B=B,bending=15*bend,tilt=tilt,E0=E0,E1=E1,at1=E0+E1,
                   at4_5=E0+R(9)*E1/2)
    return metrics


def main():
    out = {}
    for kind in ("disk","cat"):
        data = json.loads((ROOT/(kind+".json")).read_text())
        m = check(data,kind)
        out[kind] = m
        print(kind, {k: v.str(18) if isinstance(v,R) else v for k,v in m.items()})
    d,c = out["disk"],out["cat"]
    require(c["E1"]<d["E1"]<0,"slope order")
    point = (c["E0"]-d["E0"])/(d["E1"]-c["E1"])
    require(R(94351838)/10**8 < point < R(94351839)/10**8,"fixed-pair tie")
    require(c["at1"] < -R(308491)/100 and c["at4_5"] < -5602,"comparison")
    require(-3050 < d["at1"] < -3049,"disk energy")
    require(c["B"] < R(518)/100000 and c["eta"] < R(656)/1000,"shape margins")
    print("fixed pair tie:",point.str(22))


if __name__=="__main__":
    ctx.prec = 160
    main()
