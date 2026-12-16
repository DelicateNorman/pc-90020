"""Independent nodal reconstruction of all three face-polynomial tests."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def mat(n):
    # Invert the evaluation of degree-n Bernstein-form monomials
    # (without binomial factors), at all n+1 equally spaced nodes.
    a=[[Q(i)**j * Q(n-i)**(n-j)/n**n for j in range(n+1)]
       +[Q(i==j) for j in range(n+1)] for i in range(n+1)]
    for j in range(n+1):
        c=a[j][j]
        a[j]=[v/c for v in a[j]]
        for i in range(n+1):
            if i!=j:
                a[i]=[v-a[i][j]*w for v,w in zip(a[i],a[j])]
    return [row[n+1:] for row in a]


def values(x,y,u):
    # Symmetric functions via trace, squared trace norm and determinant
    # after subtracting b from each eigenvalue.
    z=x*x
    V=(1-x)**2*z*y
    b=(1-x)**2*z-V
    p=x**3-u*V/x
    S1=3*z
    S2=3*z*z-V/2
    S3=p*p
    # trace(C^2) = sum z_i^2(1-z_i)^2 + 2 sum (z_i z_j - p)^2
    power2=S1*S1-2*S2
    power3=S1*power2-S2*S1+3*S3
    tr=S1-power2
    frob=power2-2*power3+power2**2-4*p*S2+6*p*p
    e2=(tr*tr-frob)/2
    e3=S3*(1-S1+2*p)**2
    return (tr-3*b,e2-2*b*tr+3*b*b,e3-b*e2+b*b*tr-b**3)


def audit(index,degrees):
    inputs=list(product(*(range(n+1) for n in degrees)))
    def at(k):
        x,y,u=[Q(v,n) if n else Q(0) for v,n in zip(k,degrees)]
        return values((3+2*x)/5,y,2*u/5)[index]
    grid={k:at(k) for k in inputs}
    for i,n in enumerate(degrees):
        if n:
            inv=mat(n)
            grid={k:sum(inv[k[i]][j]*grid[k[:i]+(j,)+k[i+1:]]
                        for j in range(n+1)) for k in inputs}
    assert min(grid.values())>=0
    print(degrees,'total',len(inputs),'strict',sum(v>0 for v in grid.values()),
          'minimum positive',min(v for v in grid.values() if v>0))
    # Evaluate in the open cube at non-nodal points.
    for a in range(1,13):
        t=tuple(Q(v,31) for v in (2*a,a+1,30-a))
        expected=values((3+2*t[0])/5,t[1],2*t[2]/5)[index]
        assert expected==sum(grid[k]*prod(x**j*(1-x)**(n-j)
                 for x,j,n in zip(t,k,degrees)) for k in inputs)


if __name__=='__main__':
    if not __debug__:
        raise ValueError("enable assertions")
    for i,shape in enumerate(((4,1,0),(8,2,1),(12,4,4))):
        audit(i,shape)
