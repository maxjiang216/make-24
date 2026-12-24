# 183/1118: (d - c/b)/a = 24 and b/(a - d/c) = 24, in positive integers.
# (1): k := c/b = d - 24a is a positive integer, c = k b, d = 24a + k.  (2): 24 d = c (24a - b) = k b (24a - b).
# j := 24a - b > 0 (the right side is positive). Then 24a = b + j, d = b + j + k, and (2) is  j k b = 24 (j + k + b),
# i.e. 1/(jk) + 1/(kb) + 1/(bj) = 1/24: symmetric, finitely many solutions. Sorted x <= y <= z: 3/x^2 >= 1/24, x <= 8;
# for fixed x: z = 24(x + y)/(x y - 24) needs x y > 24, and z >= y gives x y^2 - 48 y - 24 x <= 0, so
# y <= (48 + sqrt(2304 + 96 x^2))/(2x) <= 70. The loop (y <= 2000) is far past it.
# Every solution (j, k, b) (any order of the three) with 24 | b + j gives a = (b + j)/24, c = k b, d = b + j + k.
from fractions import Fraction as F
from itertools import permutations
from survey48 import nm
trip = set()
for x in range(1, 9):
    for y in range(x, 2001):
        if x*y <= 24: continue
        if (24*(x + y)) % (x*y - 24): continue
        z = 24*(x + y)//(x*y - 24)
        if z >= y: trip.add((x, y, z))
assert all(x*y*z == 24*(x + y + z) for x, y, z in trip)
print('solutions of jkb = 24(j+k+b), sorted:', len(trip))
wits = []
for t in trip:
    for j, k, b in set(permutations(t)):
        if (b + j) % 24: continue
        a = (b + j)//24; c = k*b; d = b + j + k
        v = dict(a=F(a), b=F(b), c=F(c), d=F(d))
        try: ok = eval(nm[183], {}, v) == 24 and eval(nm[1118], {}, v) == 24
        except ZeroDivisionError: ok = False
        if ok: wits.append((a, b, c, d))
print('183/1118 witnesses:', sorted(wits))
if not wits: print('183/1118: no solution')
