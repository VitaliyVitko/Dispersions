from sympy import I, im, re, nsolve, pi
from tqdm import tqdm

from shared.data_io import save_dispersion_csv


def find_real_root(equation, variable, initial_guess):
    """Find a real-valued root using Newton's method, re-seeding with the real
    part whenever the solver returns a complex value.

    Parameters
    ----------
    equation : sympy expression
        The equation to solve (set equal to zero).
    variable : sympy Symbol
        The unknown to solve for.
    initial_guess : float | sympy expression
        Starting point for the solver.

    Returns
    -------
    sympy expression
        The (real) root found.
    """
    root = I
    while im(root) > 0 or im(root) < 0:
        root = nsolve(equation, variable, initial_guess, verify=False)
        initial_guess = re(root)
    return root


def calculate_dispersion(equation, variable, wavenumbers, params,
                         base_params, initial_guess, name=None,
                         k_symbol=None):
    """Sweep over *wavenumbers*, solving the dispersion equation at each
    point and optionally saving intermediate CSV results.

    The initial guess for each step is linearly extrapolated from the two
    preceding roots (falls back to the single previous root or the supplied
    *initial_guess* for the first two points).

    Parameters
    ----------
    equation : sympy expression
        Dispersion equation (already substituted with symbolic wavenumber
        components, e.g. ``DL.subs(k1, k11).subs(k2, k22)``).
    variable : sympy Symbol
        The unknown (typically ``omega``).
    wavenumbers : list[float]
        Wavenumber values to sweep.
    params : list[tuple]
        Parameter substitutions applied *before* ``base_params``.
    base_params : list[tuple]
        Base parameter substitutions applied last.
    initial_guess : float | sympy expression
        Starting guess for the first wavenumber point.
    name : str | None
        If given, intermediate results are saved to ``disp_<name>.csv``.
    k_symbol : sympy Symbol | None
        The wavenumber symbol in *equation* to substitute with each value
        from *wavenumbers*.  Required.

    Returns
    -------
    list
        Frequency values ``root / (2 * pi)`` for each wavenumber.
    """
    if k_symbol is None:
        raise ValueError("k_symbol is required")

    results = []
    frequencies = []

    with tqdm(total=len(wavenumbers)) as progressbar:
        for kval in wavenumbers:
            progressbar.update(1)

            if len(results) == 0:
                guess = initial_guess
            elif len(results) == 1:
                guess = results[-1][1]
            else:
                guess = 2 * results[-1][1] - results[-2][1]

            eq_at_k = equation.subs(k_symbol, kval).subs(params).subs(
                base_params)
            root = find_real_root(eq_at_k, variable, guess)

            results.append([kval, root])
            frequencies.append(root / (2 * pi).evalf())

            if name is not None:
                save_dispersion_csv(name, results)

    return frequencies
