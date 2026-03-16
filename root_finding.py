import cmath

class RootFindingProblem:

    def __init__(self, f=None, df=None, g=None):
        self.f = f
        self.df = df
        self.g = g

    def solve(self, method, **kwargs):
        if method == "bisection":
            return self._bisection(**kwargs)
        elif method == "fixed_point":
            return self._fixed_point(**kwargs)
        elif method == "newton":
            return self._newton(**kwargs)
        elif method == "secant":
            return self._secant(**kwargs)
        elif method == "false_position":
            return self._false_position(**kwargs)
        elif method == "steffensen":
            return self._steffensen(**kwargs)
        elif method == "muller":
            return self._muller(**kwargs)
        else:
            raise ValueError(f"Unknown method: '{method}'. Choose from bisection, fixed_point, newton, secant, false_position, steffensen, muller")

    def _bisection(self, a, b, tol=1e-7, max_iter=100):
        # check if the interval is valid
        if self.f(a) * self.f(b) >= 0:
            raise ValueError("Invalid interval: f(a) and f(b) must have opposite signs")

        for i in range(max_iter):
            c = (a + b) / 2
            fc = self.f(c)

            if abs(fc) < tol or (b - a) / 2 < tol:
                return c

            if self.f(a) * fc < 0:
                b = c
            else:
                a = c

        raise ValueError(f"Bisection did not converge after {max_iter} iterations")

    def _fixed_point(self, x0, tol=1e-7, max_iter=100):
        if self.g is None:
            raise ValueError("Missing g(x): fixed-point method needs g(x) function")

        for i in range(max_iter):
            x1 = self.g(x0)

            if abs(x1 - x0) < tol:
                return x1

            x0 = x1

        raise ValueError(f"Fixed-point iteration did not converge after {max_iter} iterations")

    def _newton(self, x0, tol=1e-7, max_iter=100):
        if self.df is None:
            raise ValueError("Missing df(x): Newton's method needs the derivative")

        for i in range(max_iter):
            fx = self.f(x0)
            dfx = self.df(x0)

            if dfx == 0:
                raise ZeroDivisionError("Derivative is zero, Newton's method failed")

            x1 = x0 - fx / dfx

            if abs(x1 - x0) < tol:
                return x1

            x0 = x1

        raise ValueError(f"Newton's method did not converge after {max_iter} iterations")

    def _secant(self, x0, x1, tol=1e-7, max_iter=100):
        for i in range(max_iter):
            fx0 = self.f(x0)
            fx1 = self.f(x1)

            if fx1 - fx0 == 0:
                raise ZeroDivisionError("Division by zero in secant method")

            x2 = x1 - fx1 * (x1 - x0) / (fx1 - fx0)

            if abs(x2 - x1) < tol:
                return x2

            x0 = x1
            x1 = x2

        raise ValueError(f"Secant method did not converge after {max_iter} iterations")

    def _false_position(self, a, b, tol=1e-7, max_iter=100):
        # same bracket check as bisection
        if self.f(a) * self.f(b) >= 0:
            raise ValueError("Invalid interval: f(a) and f(b) must have opposite signs")

        for i in range(max_iter):
            fa = self.f(a)
            fb = self.f(b)

            # the false position formula
            c = b - fb * (b - a) / (fb - fa)
            fc = self.f(c)

            if abs(fc) < tol:
                return c

            if fa * fc < 0:
                b = c
            else:
                a = c

        raise ValueError(f"False position method did not converge after {max_iter} iterations")

    def _steffensen(self, x0, tol=1e-7, max_iter=100):
        # steffensen is basically accelerated fixed point iteration
        if self.g is None:
            raise ValueError("Missing g(x): Steffensen's method needs g(x) function")

        for i in range(max_iter):
            gx = self.g(x0)
            ggx = self.g(gx)

            denom = ggx - 2 * gx + x0
            if denom == 0:
                raise ZeroDivisionError("Division by zero in Steffensen's method")

            # Aitken's delta squared formula
            x1 = x0 - (gx - x0) ** 2 / denom

            if abs(x1 - x0) < tol:
                return x1

            x0 = x1

        raise ValueError(f"Steffensen's method did not converge after {max_iter} iterations")

    def _horner(self, coeffs, x):
        # coeffs = [a_n, a_(n-1), ..., a_1, a_0]  highest degree first
        # example: x^3 - 2x + 1 => coeffs = [1, 0, -2, 1]
        result = coeffs[0]
        for i in range(1, len(coeffs)):
            result = result * x + coeffs[i]
        return result

    def _muller(self, x0, x1, x2, tol=1e-7, max_iter=100):
        # muller's method can find complex roots, so we use cmath
        x0 = complex(x0)
        x1 = complex(x1)
        x2 = complex(x2)

        for i in range(max_iter):
            f0 = self.f(x0)
            f1 = self.f(x1)
            f2 = self.f(x2)

            h1 = x1 - x0
            h2 = x2 - x1

            d1 = (f1 - f0) / h1
            d2 = (f2 - f1) / h2

            a = (d2 - d1) / (h2 + h1)
            b = a * h2 + d2
            c = f2

            # discriminant
            disc = cmath.sqrt(b**2 - 4*a*c)

            # choose the denominator with larger absolute value to avoid cancellation
            if abs(b + disc) > abs(b - disc):
                denom = b + disc
            else:
                denom = b - disc

            if denom == 0:
                raise ZeroDivisionError("Zero denominator in Muller's method")

            dx = -2 * c / denom
            x3 = x2 + dx

            if abs(dx) < tol:
                return x3

            x0 = x1
            x1 = x2
            x2 = x3

        raise ValueError(f"Muller's method did not converge after {max_iter} iterations")
