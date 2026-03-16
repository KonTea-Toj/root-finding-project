# Root Finding Project

This is a mini project for Numerical Analysis (Chapter 4).
We implemented a Python class called `RootFindingProblem` that can solve f(x) = 0
using several classical numerical methods.

---

## Methods Implemented

1. **Bisection Method** - splits interval in half each time
2. **Fixed-Point Iteration** - rewrites f(x)=0 as x=g(x) and iterates
3. **Newton's Method** - uses tangent line to find next guess
4. **Secant Method** - like Newton but no derivative needed
5. **False Position (Regula Falsi)** - like bisection but uses a better midpoint
6. **Horner's Method** - efficient polynomial evaluation
7. **Muller's Method** - fits a parabola through 3 points, can find complex roots
8. **Steffensen's Method** - accelerated version of fixed-point iteration (bonus)

---

## How Each Algorithm Works

### Bisection
Pick interval [a, b] where f(a) and f(b) have opposite signs.
Keep cutting the interval in half and keep the side where the sign changes.
Repeat until the interval is small enough.

### Fixed-Point Iteration
Rewrite f(x) = 0 as x = g(x).
Start with a guess x0 and keep doing x_new = g(x_old) until it stops changing.

### Newton's Method
Start with a guess x0.
x_new = x_old - f(x_old) / f'(x_old)
Needs the derivative. Converges very fast.

### Secant Method
Same idea as Newton but approximate the derivative using two previous points.
x2 = x1 - f(x1) * (x1 - x0) / (f(x1) - f(x0))
No derivative needed.

### False Position
Like bisection but instead of using the midpoint, use the point where the
secant line crosses zero. Keeps the bracket valid.

### Horner's Method
Evaluates a polynomial efficiently using nested multiplication.
Instead of computing each power separately, rewrite:
a_n*x^n + ... + a_0 = (...((a_n * x + a_{n-1}) * x + a_{n-2})...)

### Muller's Method
Fits a parabola through 3 points and finds the root of that parabola.
Uses the quadratic formula so it can return complex roots too.
Uses cmath for complex number support.

### Steffensen's Method
Uses Aitken's delta squared acceleration on top of fixed-point iteration
to speed up convergence.

---

## File Structure

```
root-finding-project/
├── root_finding.py   # the RootFindingProblem class
├── examples.py       # demo of all methods
└── README.md         # this file
```

---

## How to Run

Make sure you have Python 3 installed.
No extra libraries needed (only uses built-in `cmath`).

```bash
python examples.py
```

---

## Quick Code Example

```python
from root_finding import RootFindingProblem

f  = lambda x: x**3 - x - 2
df = lambda x: 3*x**2 - 1
g  = lambda x: (x + 2) ** (1/3)

# bisection
p = RootFindingProblem(f=f)
print(p.solve("bisection", a=1, b=2))

# newton
p = RootFindingProblem(f=f, df=df)
print(p.solve("newton", x0=1.5))

# secant
p = RootFindingProblem(f=f)
print(p.solve("secant", x0=1, x1=2))

# complex root with muller
f2 = lambda x: x**2 + 1
p = RootFindingProblem(f=f2)
print(p.solve("muller", x0=0, x1=1, x2=2))
```
