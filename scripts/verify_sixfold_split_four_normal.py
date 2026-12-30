"""第六行の標準形候補の四関数の Jacobian と Hamilton 直線の恒等式。"""
import sympy as s

r, S, w, v, t = s.symbols("r S w v t")
B = w*v-1
x, y, z = r*w, v, S*B**2-r*w**2-v**2
e = r*z+x**2+r*y**2
Q = x*y-r
assert s.expand(e-r*S*B**2) == 0 and s.expand(Q-r*B) == 0
coordinates = (r, S, w, v)
functions = (S, -r+S*(r*w**2+2*v/r), -1/r+S*(v**2/r**2+2*w), S/r)
jac = s.Matrix(functions).jacobian(coordinates).det(method="berkowitz")
ratio = s.cancel(jac*r**3/(S**3*B))
assert abs(ratio) == 4
f = sum(t**i * h for i, h in enumerate(functions))
K = s.diff(f, S)
# 一般軌道上で r で微分する。分母 2 r K を払った式を使う。
den = 2*r*K
velocity = [den, -2*r*s.diff(f, r), -B*s.diff(K, v), B*s.diff(K, w)]


def deriv(h):
    return s.expand(sum(d*s.diff(h, c) for c, d in zip(coordinates, velocity)))


assert deriv(f) == 0
for h in (x, y, z):
    dh = deriv(h)
    assert s.expand(den*deriv(dh)-dh*deriv(den)) == 0
print("Jacobian factor", ratio, "and Hamiltonian lines verified")
