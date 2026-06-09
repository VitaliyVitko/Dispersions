from matplotlib import pyplot as plt


def setup_dispersion_plot(ylabel='frequency, rad/Hz',
                          title='Dispersion characteristics',
                          xlabel='wavenumber, rad/m'):
    """Apply common axis labels, title and grid to the current plot.

    Parameters
    ----------
    ylabel : str
    title : str
    xlabel : str
    """
    plt.ylabel(ylabel)
    plt.title(title)
    plt.grid()
    plt.xlabel(xlabel)
