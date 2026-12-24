# 51/1097: (d/c + b)/a = 24 and b/(a/d + c) = 24, in positive integers.
# (1): k := d/c = 24a - b is a positive integer, d = k c.  (2): b = 24c + 24a/d, so m := 24a/d is a positive integer.
# 24a = b + k = 24c + m + k and 24a = m d = m k c: so m k c = 24 c + m + k, c = (m + k)/(m k - 24), 24 | m + k.
# c >= 1 needs m k > 24 and m + k >= m k - 24, i.e. (m - 1)(k - 1) <= 25: m, k <= 26. Every solution checked exactly.
from fractions import Fraction as F
from survey48 import nm
wits = []; cases = 0
for m in range(1, 27):
    for k in range(1, 27):
        if m*k <= 24 or (m + k) % (m*k - 24): continue
        c = (m + k)//(m*k - 24); cases += 1
        if (24*c + m + k) % 24: continue
        a = (24*c + m + k)//24; b = 24*c + m; d = k*c
        v = dict(a=F(a), b=F(b), c=F(c), d=F(d))
        if eval(nm[51], {}, v) == 24 and eval(nm[1097], {}, v) == 24: wits.append((a, b, c, d))
print('51/1097: %d (m, k) with integer c; witnesses %s' % (cases, wits))
assert not wits
print('51/1097: no solution')
