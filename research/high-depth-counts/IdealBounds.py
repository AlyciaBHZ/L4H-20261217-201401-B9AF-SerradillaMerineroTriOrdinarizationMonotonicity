from fractions import Fraction as F
from itertools import product

z = F(367, 1000)
assert 2*z+2*z*z > 1

def pair(d, kind):
    letters = [(k,r) for k in range(1,d+1) for r in range(min(k,d-1)+1)]
    def allowed(i,j):
        k,r = i
        l,s = j
        return k+l >= d if kind == 'K' else min(k+s,l+r) >= d-1
    return sum(z**(i[0]+j[0]) for i,j in product(letters, repeat=2) if allowed(i,j))

assert pair(3,'R') < F(991,1000)**2
assert pair(4,'K') < F(852,1000)
assert pair(4,'R') < F(607,1000)
assert pair(5,'R') < F(318,1000)
tail = (1/(1-z)**2-1)**2 - sum((i+1)*(j+1)*z**(i+j)
                                for i,j in product(range(1,4),repeat=2) if i+j<=4)
assert tail < F(652,1000)
a,b,c = 2*z,3*z*z+3*z**3,2*z*z
t = F(991,1000)
assert t*t > b*t+a*b
bounds = [(b,F(107,100)), (c,F(4,5))]
for x,u in bounds:
    assert a*x*x+b*(a+x)**2 < u*u
    for y,v in bounds:
        assert a*(x+y)+x*y < u*v
assert F(852,1000)*F(107,100)**2 < 1
print("All rational bounds verified at z =", z)
