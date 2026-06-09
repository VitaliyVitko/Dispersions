from sympy import sqrt, atan, pi


def wavenumber_components(k, omega, epsilon1, epsilon2, c):
    """Return transverse wavenumber expressions ``(k1, k2)`` used in slab
    waveguide dispersion relations.

    Parameters
    ----------
    k, omega, epsilon1, epsilon2, c : sympy symbols / expressions

    Returns
    -------
    tuple[sympy.Expr, sympy.Expr]
        ``(k1, k2)`` where ``k1 = sqrt(k**2 - omega**2 * epsilon1 / c**2)``
        and ``k2 = sqrt(omega**2 * epsilon2 / c**2 - k**2)``.
    """
    k1 = sqrt(k ** 2 - omega ** 2 * epsilon1 / c ** 2)
    k2 = sqrt(omega ** 2 * epsilon2 / c ** 2 - k ** 2)
    return k1, k2


def dielectric_layer_dispersion(k2, a, k1, m):
    """Dispersion equation for electromagnetic waves in a dielectric layer.

    Parameters
    ----------
    k2, a, k1, m : sympy symbols / expressions

    Returns
    -------
    sympy.Expr
        ``k2 * a - atan(k1 / k2) - (m - 1) * pi / 2``
    """
    return k2 * a - atan(k1 / k2) - (m - 1) * (pi / 2)


def light_cone(c_sym, epsilon, wavenumbers, params):
    """Compute light-cone frequencies for a list of wavenumber values.

    Parameters
    ----------
    c_sym : sympy expression
        Speed of light symbol.
    epsilon : sympy expression
        Dielectric constant symbol.
    wavenumbers : list[float]
        Wavenumber values.
    params : list[tuple]
        Substitution parameters.

    Returns
    -------
    list
        Frequency values ``(c / sqrt(epsilon)) * k`` evaluated at each
        wavenumber after parameter substitution.
    """
    return [(c_sym / sqrt(epsilon) * kval).subs(params) for kval in wavenumbers]
