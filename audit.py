"""Independent geometric and energetic audit; not used for proof rounding."""
from collections import defaultdict
from copy import deepcopy
from pathlib import Path
import json
import mpmath as mp
from flint import ctx
import check

mp.mp.dps=66
ctx.prec=240
ROOT=Path(__file__).resolve().parent


def add(a,b):
    return [x+y for x,y in zip(a,b)]


def times(t,x):
    return [t*v for v in x]


def sub(a,b):
    return add(a,times(-1,b))


def dot(a,b):
    return mp.fdot(a,b)


def mag(a):
    return mp.sqrt(dot(a,a))


def unit(a):
    return times(1/mag(a),a)


def area_normal(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def independent(d):
    if d['kind']=='cat':
        X=[]
        for r,n,h in d['sites']:
            z=r*mp.expjpi(mp.mpf(n)/20)
            X.append(times(mp.mpf('1e-9'),[z.real,z.imag,h]))
    else:
        X=[[mp.mpf(i)+mp.mpf(j)/2,j*mp.sqrt(3)/2,mp.mpf(0)] for i,j in d['sites']]
    U=list(map(unit,d['directors']))
    S=defaultdict(list)
    normal=[[0]*3 for _ in X]
    for face in d['faces']:
        for off in range(3):
            i,j,k=face[off:]+face[:off]
            a,b=sub(X[j],X[i]),sub(X[k],X[i])
            theta=mp.acos(dot(a,b)/mag(a)/mag(b))
            normal[i]=add(normal[i],times(theta,unit(area_normal(a,b))))
            S[min(j,k),max(j,k)].append(mp.cot(theta)/2)
    rim=set()
    base=slope=0
    W=[[0]*300 for _ in X]
    for (i,j),weights in S.items():
        a,b=U[i],U[j]
        e=sub(X[j],X[i])
        W[i][j]=W[j][i]=sum(weights)
        if len(weights)==1:
            rim.update((i,j))
            base+=6*mag(e)
        # Chirality from a determinant, using the opposite (j,i) orientation.
        base+=2-6*dot(a,b)**2
        z=unit(sub(X[i],X[j]))
        det=sum(b[t]*a[(t+1)%3]*z[(t+2)%3]-b[t]*a[(t+2)%3]*z[(t+1)%3]
                for t in range(3))
        slope-=4*dot(a,b)*det
    for i,weights in enumerate(W):
        base+=2*(1-dot(unit(normal[i]),U[i])**2)
        if i in rim:
            continue
        e=[(w,sub(X[i],X[j])) for j,w in enumerate(weights) if w]
        A=sum(w*dot(y,y) for w,y in e)/4
        base+=15*sum(v*w*dot(y,z) for v,y in e for w,z in e)/A
    return base,slope


def test(kind):
    raw=json.loads((ROOT/(kind+'.json')).read_text())
    base,slope=independent(raw)
    ref=check.check(raw,kind)
    for name,val in [('E0',base),('E1',slope)]:
        err=mp.fabs(val-mp.mpf(ref[name].mid().str(60,radius=False)))
        print(kind,name,mp.nstr(val,28),'independent error',mp.nstr(err,3))
        assert err < mp.mpf('1e-50')
    gauge=deepcopy(raw)
    for i in range(0,300,3):
        gauge['directors'][i]=times(-1,gauge['directors'][i])
    flipped=check.check(gauge,kind)
    for key in ['E0','E1']:
        assert ref[key].overlaps(flipped[key])
    errors=[]
    for j in range(7):
        d=deepcopy(raw)
        if j==0: d['faces'][1].reverse()
        if j==1: d['faces'].append(d['faces'][2])
        if j==2: d['directors'][181]=[0,0,0]
        if j==3: d['sites'][2]=d['sites'][3]
        if j==4: d['faces'].pop(250)
        if j in [5,6]:
            if kind=='cat':
                for p in d['sites']:
                    p[0]=p[0]//2 if j==5 else p[0]*2
            elif j==5:
                d['directors'][200]=[1,0,0]
            else:
                d['sites'][22][0]+=10
        try:
            check.check(d,kind)
        except ValueError as exc:
            errors.append(str(exc))
        else:
            raise RuntimeError((kind,j))
    print(kind,'100 sign changes invariant; rejected:',errors)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    for kind in ("cat","disk"):
        test(kind)
