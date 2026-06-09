import pytest
import numpy as np
from unittest.mock import patch
from sympy import (
    Symbol, symbols, sqrt, nsolve, I, pi, re, im, sin, cos, atan, tan, exp,
    var, Rational,
)

from Dielectric_layer.main import Dispersion, plotSetup


# ---------------------------------------------------------------------------
# Dispersion.calculation – full dispersion computation loop
# ---------------------------------------------------------------------------

class TestDispersionCalculation:
    """Tests for the main computation loop ``Dispersion.calculation``."""

    def test_returns_list_matching_wavenumber_length(self, tmp_path, monkeypatch):
        """Result list has the same length as the wavenumber input."""
        monkeypatch.chdir(tmp_path)
        from Dielectric_layer.main import omega, k as k_sym
        expr = omega - k_sym  # trivial: root is omega == k
        kk = [100.0, 200.0, 300.0]
        result = Dispersion.calculation(expr, omega, kk, [], 100.0, "test_len")
        assert len(result) == len(kk)

    def test_roots_scale_with_wavenumber(self, tmp_path, monkeypatch):
        """For omega − k = 0 the root ω should equal the wavenumber."""
        monkeypatch.chdir(tmp_path)
        from Dielectric_layer.main import omega, k as k_sym, pi as sym_pi
        expr = omega - k_sym
        kk = [100.0, 200.0, 300.0]
        dc = Dispersion.calculation(expr, omega, kk, [], 100.0, "test_scale")
        for val, expected_k in zip(dc, kk):
            # dc values are root / (2*pi)
            root_omega = float(val) * float((2 * sym_pi).evalf())
            assert abs(root_omega - expected_k) < 1e-6

    def test_writes_csv_file(self, tmp_path, monkeypatch):
        """Verify that a CSV file is created during calculation."""
        monkeypatch.chdir(tmp_path)
        from Dielectric_layer.main import omega, k as k_sym
        expr = omega - k_sym
        kk = [100.0]
        Dispersion.calculation(expr, omega, kk, [], 100.0, "csvcheck")
        csv_path = tmp_path / "disp_csvcheck.csv"
        assert csv_path.exists()

    def test_extrapolation_branch_with_three_points(self, tmp_path, monkeypatch):
        """Exercise the len(result_massive) > 1 extrapolation branch."""
        monkeypatch.chdir(tmp_path)
        from Dielectric_layer.main import omega, k as k_sym
        expr = omega - k_sym
        kk = [100.0, 200.0, 300.0, 400.0]
        dc = Dispersion.calculation(expr, omega, kk, [], 100.0, "test_extrap")
        assert len(dc) == 4


# ---------------------------------------------------------------------------
# Dispersion.fr  –  Newton root finder that iterates until the root is real
# ---------------------------------------------------------------------------

class TestDispersionFr:
    """Tests for the Newton-method root finder ``Dispersion.fr``."""

    def test_finds_real_root_of_simple_polynomial(self):
        x = Symbol("x")
        expr = x ** 2 - 4  # roots at x = ±2
        root = Dispersion.fr(expr, x, 1.5)
        assert abs(float(root) - 2.0) < 1e-10

    def test_finds_negative_real_root(self):
        x = Symbol("x")
        expr = x ** 2 - 9  # roots at x = ±3
        root = Dispersion.fr(expr, x, -2.5)
        assert abs(float(root) - (-3.0)) < 1e-10

    def test_finds_root_of_transcendental_equation(self):
        x = Symbol("x")
        expr = sin(x)  # root at x = pi near 3
        root = Dispersion.fr(expr, x, 3.0)
        assert abs(float(root) - float(pi)) < 1e-8

    def test_finds_root_of_cubic(self):
        x = Symbol("x")
        expr = x ** 3 - 8  # root at x = 2
        root = Dispersion.fr(expr, x, 1.5)
        assert abs(float(root) - 2.0) < 1e-10

    def test_result_is_purely_real(self):
        x = Symbol("x")
        expr = x ** 2 - 1
        root = Dispersion.fr(expr, x, 0.8)
        assert im(root) == 0


# ---------------------------------------------------------------------------
# Dispersion.rearr  –  reverse-zip two lists
# ---------------------------------------------------------------------------

class TestDispersionRearr:
    """Tests for the array rearrangement helper ``Dispersion.rearr``."""

    def test_basic_rearrangement(self):
        m2 = [1, 2, 3]
        m1 = [10, 20, 30]
        result = Dispersion.rearr(m2, m1)
        assert result == [[3, 30], [2, 20], [1, 10]]

    def test_single_element(self):
        result = Dispersion.rearr([5], [50])
        assert result == [[5, 50]]

    def test_preserves_length(self):
        m2 = list(range(10))
        m1 = list(range(10, 20))
        result = Dispersion.rearr(m2, m1)
        assert len(result) == 10

    def test_result_pairs_are_reversed(self):
        m2 = [1, 2, 3, 4]
        m1 = ["a", "b", "c", "d"]
        result = Dispersion.rearr(m2, m1)
        # After reversing both lists, first pair should be last original items
        assert result[0] == [4, "d"]
        assert result[-1] == [1, "a"]

    def test_empty_lists(self):
        result = Dispersion.rearr([], [])
        assert result == []

    def test_mutates_input_lists(self):
        """rearr reverses input lists in-place – verify this behaviour."""
        m2 = [1, 2, 3]
        m1 = [10, 20, 30]
        Dispersion.rearr(m2, m1)
        assert m2 == [3, 2, 1]
        assert m1 == [30, 20, 10]


# ---------------------------------------------------------------------------
# plotSetup  –  matplotlib plot label configuration
# ---------------------------------------------------------------------------

class TestPlotSetup:
    """Tests for the ``plotSetup`` helper that configures matplotlib axes."""

    @patch("Dielectric_layer.main.plt")
    def test_sets_ylabel(self, mock_plt):
        plotSetup()
        mock_plt.ylabel.assert_called_once_with("frequency, rad/Hz")

    @patch("Dielectric_layer.main.plt")
    def test_sets_xlabel(self, mock_plt):
        plotSetup()
        mock_plt.xlabel.assert_called_once_with("wavenumber, rad/m")

    @patch("Dielectric_layer.main.plt")
    def test_sets_title(self, mock_plt):
        plotSetup()
        mock_plt.title.assert_called_once_with("Dispersion characteristics")

    @patch("Dielectric_layer.main.plt")
    def test_enables_grid(self, mock_plt):
        plotSetup()
        mock_plt.grid.assert_called_once()

    @patch("Dielectric_layer.main.plt")
    def test_returns_none(self, mock_plt):
        result = plotSetup()
        assert result is None


# ---------------------------------------------------------------------------
# Module-level symbolic definitions sanity checks
# ---------------------------------------------------------------------------

class TestModuleSymbols:
    """Verify that the module-level symbolic expressions are well-formed."""

    def test_dispersion_law_DL_is_symbolic(self):
        from Dielectric_layer.main import DL
        assert DL.free_symbols  # should contain symbolic variables

    def test_wave_vector_k11_depends_on_expected_symbols(self):
        from Dielectric_layer.main import k11
        names = {str(s) for s in k11.free_symbols}
        assert "k" in names
        assert "omega" in names

    def test_wave_vector_k22_depends_on_expected_symbols(self):
        from Dielectric_layer.main import k22
        names = {str(s) for s in k22.free_symbols}
        assert "k" in names
        assert "omega" in names

    def test_paramb_contains_five_substitutions(self):
        from Dielectric_layer.main import paramb
        assert len(paramb) == 5

    def test_DLF_ferrite_expression_exists(self):
        from Dielectric_layer.main import DLF
        assert DLF.free_symbols

    def test_DLFF_ferrite_ferroelectric_expression_exists(self):
        from Dielectric_layer.main import DLFF
        assert DLFF.free_symbols
