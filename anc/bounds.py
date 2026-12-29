"""Arb checks for the hard-wall bound, spectral estimates and quadrature."""
from math import factorial
import struct
import sys
from flint import arb as a, ctx, fmpq

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
ctx.prec = 140
pi = a.pi()
log = lambda x: a(x).log()
exact = lambda f: a(fmpq(*float(f).as_integer_ratio()))

# Entropy per planar site. The alternating sum is a lower bound.
L = log(a(3)/2) + 4*sum((-1)**i/a(2*i+1)**2 for i in range(100))/pi
B = (1+log(5)+log(a(3)/2)/2-(2*L-log(4))/4
     +(1+log(12)-L+log(3))/2 + a(29)/30 + 2*log(a(7)/5))
print("Hard-wall upper bound", B)
assert B < a("5.51843")

# Lower spectral bound on the extended real domain.
for i in range(40,105):
    for j in range(-12,112):
        r = a(2*i+1,1)/200
        u = a(2*j+1,1)/200
        s = sum((2*(pi*r*x/6).sin())**2 for x in (2*u,3+u,3-u))/9
        assert s > a(".68")*r*r
        assert s/(1+4/(a("4.5")*s)+1/a("4.5")) > a(".225")*r*r
u = a("1.12")
assert pi*(a(6)/27).sqrt() > a("1.48")
assert pi*((6+2*u*u)/27).sqrt() < a("1.8")
assert (1+u)*pi/3 < a("2.23")
for x in ((3+u)*pi/15,a("2.23")*a(".4")):
    assert x.sin()/x > a(".86")
Y = a(".176")
assert a("4.5")*(a(".86")*a("1.48")*Y)**2 > a(".225")
assert a(".475")**2 > a(".225")
assert a(".86")*a("1.48")*(1-Y**2) > (a(".475")+a("2.23")*Y
        +Y*(a(".475")+a("1.62")*a(".4")+a("2.23")*Y))

# Bernstein ellipses and loss of coercivity.
tau, rho = a(20)/33, a(7)/4
c, b = (rho+1/rho)/2, (rho-1/rho)/2
t = (1-tau)/(1+tau)
assert t*b/(1-(c*t)**2).sqrt() < a(".151")
assert (1+c*t)/(1+t) < a("1.032") and (1-c*t)/(1-t) > a(".94")
assert b/2 < a(".295") and (c-1)/2 < a(".12")
assert pi*(1-tau)*b/3 < a(".32") and pi*b/6 < a(".32")
assert (1+tau+c*(1-tau))/2 < a("1.05")
for delta, ell, m, R in [(".151",4,2,"1.032"),(".295",2,1,"1")]:
    x = pi*a(delta)*a(R)/3
    loss = 6*((ell*x).cosh()-1)/a("3.06")+2*((m*x).cosh()-1)/a(".225")
    assert loss < a(".88")*a(R)**2
r0 = tau**17
mu = a(".12")*a(".225")*(a(".94")*r0)**2
assert -log(mu)<25 and log(32+16/mu)<25 and 3*(25+pi/2)<100
assert 3*(2+2*a(".64").cosh())+2 < 32 and 2*a(".32").exp()<4
err = sum(tau**(2*j)*(1-tau)*210*8*rho**(-2*max(10,26-j))/(1-1/rho)
          for j in range(17))
tail = a("1.5")*r0**2*(log(14/a(".225")/r0**2)+1)
print("Product rule", err, "omitted integral", tail)
assert err<a("1.82e-8") and tail<a("1.341e-6") and err+tail<a("1.6e-6")
assert r0>a(".0002") and a("1.5")*log(14/a(".225")/r0**2)<40
assert abs(exact(1.04719755119659775)-pi/3)<a("3e-16")
assert a("2.1")**30/factorial(30)<a("1e-21")

# Gauss-Legendre rule including 2r and both interval changes.
count = 0
with open(sys.argv[1], "wb") as out:
    for j in range(17):
        n = max(10,26-j)
        nodes = [a.legendre_p_root(n,i,weight=True) for i in range(n)]
        hi = tau**j
        lo = hi*tau
        for x,w in nodes:
            r = (lo+hi+(hi-lo)*x)/2
            for y,v in nodes:
                u = (1+y)/2
                z = r*(hi-lo)*w*v/2
                for k in (r,u,z):
                    assert abs(k-exact(k)) < k*a("2e-16")
                out.write(struct.pack("ddd",float(r),float(u),float(z)))
                count += 1
assert count == 5916
