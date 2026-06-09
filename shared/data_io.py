import numpy as np


def rearrange_arrays(array_x, array_y):
    """Pair two lists element-wise (both reversed) into ``[[x, y], ...]``.

    Useful for saving paired wavenumber / frequency data to CSV.

    Parameters
    ----------
    array_x : list
    array_y : list

    Returns
    -------
    list[list]
    """
    array_x_rev = list(reversed(array_x))
    array_y_rev = list(reversed(array_y))
    return [[array_x_rev[i], array_y_rev[i]] for i in range(len(array_y_rev))]


def save_dispersion_csv(name, data, delimiter=" ,"):
    """Save dispersion data to a CSV file.

    Parameters
    ----------
    name : str
        File name suffix; the file is written as ``disp_<name>.csv``.
    data : array-like
        Two-column data (wavenumber, root).
    delimiter : str
    """
    np.savetxt('disp_' + str(name) + '.csv', data, delimiter=delimiter)
