"""Exact coefficient and rim checks. Standard Python with SymPy for polynomials."""
import sympy as s


def triangle():
    x,y,u = axes = s.symbols('x y u')
    q = x**2
    V = x**2*(1-x)**2*y
    p = x**3-u*x*(1-x)**2*y
    D = 1-3*q+2*p
    T = 3*q*(1-q)-V
    S = (3*q*q-V/2)*D
    b = x**2*(1-x)**2-V
    exprs = [T-3*b,S-2*b*T+3*b**2,p*p*D*D-b*S+b*b*(T-b)]
    limits = [(s.Rational(3,5),1),(0,1),(0,s.Rational(2,5))]
    for i,f in enumerate(exprs,1):
        g = s.Poly(f,*axes)
        # Degree-padded positive orthant transform, one direction at a time.
        for j,(lo,hi) in enumerate(limits):
            t = axes[j]
            n = g.degree(t)
            g = s.Poly(sum(c*(lo+hi*t)**m[j]*(1+t)**(n-m[j])*
                           s.prod(z**e for z,e in zip(axes,m) if z!=t)
                           for m,c in g.terms()),*axes)
        assert min(g.coeffs()) > 0
        print('invariant',i,'degrees',g.degree_list(),'positive',len(g.terms()),
              'minimum',min(g.coeffs()))


def rim():
    R = s.Rational
    cases = [(1, R(60556,10**5),R(81025,10**5),R(3381,10**4)),
             (R(9,2), R(649,100),R(1009,100),R(423,100))]
    for k,f,b,slope in cases:
        assert (3+f)**2>9+4*k*k
        for m,d2 in enumerate((0,1,3,4,3)):
            target = b+(m-2)*slope
            if m>2 and k==1:
                target -= R(1,4)
            assert target>0 and (2*target+6*m+2)**2>(6*m+2)**2+16*k*k*d2
        assert 2*slope>f
        minimum = min(-3600+n*(10-f-b)+(min(2*slope-f,R(1,4)) if k==1 else 0)
                      for n in range(60,301))
        assert minimum > -R(30849,10) if k==1 else minimum >= -5574
        print('k',k,'lower',minimum)


if __name__=='__main__':
    if not __debug__:
        raise ValueError("enable assertions")
    triangle()
    rim()
