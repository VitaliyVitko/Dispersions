import pytest
from sympy import I, exp, Symbol, simplify, N, Abs

from ActiveRing.main import (
    transfer_function_series,
    transfer_function_closed,
    n, z, beta, alpha, X0,
)


class TestTransferFunctionSeries:
    """Tests for the infinite-series transfer function."""

    def test_returns_symbolic_expression(self):
        hp = transfer_function_series()
        assert hp.free_symbols  # must contain free symbols

    def test_depends_on_expected_symbols(self):
        hp = transfer_function_series()
        names = {str(s) for s in hp.free_symbols}
        assert "X0" in names
        assert "z" in names

    def test_numeric_evaluation(self):
        hp = transfer_function_series()
        val = hp.subs(beta, 1).subs(X0, 0.1).subs(alpha, 1).subs(z, 1).evalf()
        # Value should be a finite complex number
        assert abs(complex(val)) < 1e6  # sanity: not divergent


class TestTransferFunctionClosed:
    """Tests for the closed-form transfer function."""

    def test_returns_symbolic_expression(self):
        HP = transfer_function_closed()
        assert HP.free_symbols

    def test_depends_on_expected_symbols(self):
        HP = transfer_function_closed()
        names = {str(s) for s in HP.free_symbols}
        assert "X0" in names
        assert "z" in names

    def test_numeric_evaluation(self):
        HP = transfer_function_closed()
        val = HP.subs(beta, 1).subs(X0, 0.1).subs(alpha, 1).subs(z, 1).evalf()
        assert abs(complex(val)) < 1e6


class TestSeriesClosedEquivalence:
    """The series and closed-form expressions must agree numerically."""

    @pytest.mark.parametrize(
        "beta_val,alpha_val,X0_val,z_val",
        [
            (1, 1, 0.1, 1),
            (2, 0.5, 0.2, 0.5),
            (0.5, 2, 0.05, 2),
            (3, 0.1, 0.3, 0.3),
        ],
    )
    def test_series_matches_closed_form(self, beta_val, alpha_val, X0_val, z_val):
        hp = transfer_function_series()
        HP = transfer_function_closed()
        subs = {beta: beta_val, alpha: alpha_val, X0: X0_val, z: z_val}
        val_series = complex(hp.subs(subs).evalf())
        val_closed = complex(HP.subs(subs).evalf())
        assert abs(val_series - val_closed) < 1e-8, (
            f"Mismatch: series={val_series}, closed={val_closed}"
        )

    def test_zero_coupling_gives_zero(self):
        """When X0 → 0 both forms should vanish."""
        hp = transfer_function_series()
        HP = transfer_function_closed()
        subs = {beta: 1, alpha: 1, X0: 0, z: 1}
        assert abs(complex(hp.subs(subs).evalf())) < 1e-12
        assert abs(complex(HP.subs(subs).evalf())) < 1e-12
