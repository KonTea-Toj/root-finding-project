from root_finding import RootFindingProblem
import cmath

print("=" * 50)
print("Root Finding Examples")
print("=" * 50)

# we use f(x) = x^3 - x - 2 for most methods
# it has a real root near x = 1.5214

f  = lambda x: x**3 - x - 2
df = lambda x: 3*x**2 - 1          # derivative of f
g  = lambda x: (x + 2) ** (1/3)    # rearranged: x = (x+2)^(1/3)

# ---------------------------------------------------
# 1. Bisection Method
# ---------------------------------------------------
print("\n--- Bisection Method ---")
p = RootFindingProblem(f=f)
root = p.solve("bisection", a=1, b=2)
print(f"Root: {root}")
print(f"Check f(root) = {f(root):.2e}")

# ---------------------------------------------------
# 2. Fixed-Point Iteration
# ---------------------------------------------------
print("\n--- Fixed-Point Iteration ---")
p = RootFindingProblem(f=f, g=g)
root = p.solve("fixed_point", x0=1.5)
print(f"Root: {root}")
print(f"Check f(root) = {f(root):.2e}")

# ---------------------------------------------------
# 3. Newton's Method
# ---------------------------------------------------
print("\n--- Newton's Method ---")
p = RootFindingProblem(f=f, df=df)
root = p.solve("newton", x0=1.5)
print(f"Root: {root}")
print(f"Check f(root) = {f(root):.2e}")

# ---------------------------------------------------
# 4. Secant Method
# ---------------------------------------------------
print("\n--- Secant Method ---")
p = RootFindingProblem(f=f)
root = p.solve("secant", x0=1, x1=2)
print(f"Root: {root}")
print(f"Check f(root) = {f(root):.2e}")

# ---------------------------------------------------
# 5. False Position Method
# ---------------------------------------------------
print("\n--- False Position Method ---")
p = RootFindingProblem(f=f)
root = p.solve("false_position", a=1, b=2)
print(f"Root: {root}")
print(f"Check f(root) = {f(root):.2e}")

# ---------------------------------------------------
# 6. Horner's Method (polynomial evaluation)
# ---------------------------------------------------
# evaluate p(x) = x^3 - x - 2 at x = 1.5214
# coefficients from highest to lowest: [1, 0, -1, -2]
print("\n--- Horner's Method ---")
p = RootFindingProblem()
coeffs = [1, 0, -1, -2]   # x^3 + 0x^2 - x - 2
x_val = 1.5213797
result = p._horner(coeffs, x_val)
print(f"p({x_val}) = {result:.6f}")

# we can also use horner inside a solver
# just wrap it in a lambda
f_horner = lambda x: p._horner(coeffs, x)
solver = RootFindingProblem(f=f_horner)
root = solver.solve("bisection", a=1, b=2)
print(f"Root found with Horner + Bisection: {root}")

# ---------------------------------------------------
# 7. Muller's Method (complex root example)
# ---------------------------------------------------
# f(x) = x^2 + 1 has complex roots: +i and -i
print("\n--- Muller's Method (complex roots) ---")
f_complex = lambda x: x**2 + 1
p = RootFindingProblem(f=f_complex)
root = p.solve("muller", x0=0, x1=1, x2=2)
print(f"Root: {root}")
print(f"Check f(root) = {f_complex(root):.2e}")

# ---------------------------------------------------
# Bonus: Steffensen's Method
# ---------------------------------------------------
print("\n--- Steffensen's Method (bonus) ---")
p = RootFindingProblem(f=f, g=g)
root = p.solve("steffensen", x0=1.5)
print(f"Root: {root}")
print(f"Check f(root) = {f(root):.2e}")

print("\n" + "=" * 50)
print("All examples ran successfully!")
print("=" * 50)
