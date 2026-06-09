import logging

from sympy import *
import numpy as np
from matplotlib import pyplot as plt
from tqdm import tqdm

logger = logging.getLogger(__name__)

_MAX_FR_ITERATIONS = 50


class ConvergenceError(RuntimeError):
    """Raised when the Newton solver fails to converge to a real root."""


class Dispersion:
    # find root with Newton method
    def fr(self, variable, close_root, max_iter=_MAX_FR_ITERATIONS):
        solve_root = I
        iteration = 0
        while (im(solve_root) > 0) or (im(solve_root) < 0):
            if iteration >= max_iter:
                raise ConvergenceError(
                    f"fr() did not converge to a real root after {max_iter} "
                    f"iterations (last root={solve_root}, close_root={close_root})"
                )
            try:
                solve_root = nsolve(self, variable, close_root, verify=False)
            except (ValueError, ZeroDivisionError) as exc:
                raise ConvergenceError(
                    f"nsolve failed at close_root={close_root}: {exc}"
                ) from exc
            close_root = re(solve_root)
            iteration += 1
        return solve_root

    # rearrangement of massive if necessary
    def rearr(massive_2, massive_1):
        if len(massive_2) != len(massive_1):
            raise ValueError(
                f"rearr() requires equal-length lists, "
                f"got {len(massive_2)} and {len(massive_1)}"
            )
        rev2 = list(reversed(massive_2))
        rev1 = list(reversed(massive_1))
        return [[rev2[p], rev1[p]] for p in range(len(rev1))]

    def calculation(self, variable, wavenumber_massive, parameters, close_root, name):
        result_massive = []  # result massive for save
        dc = []  # result massive for plot
        skipped = 0
        with tqdm(total=len(wavenumber_massive)) as progressbar:  # add active bar for total number of points in calculation
            for p in range(len(wavenumber_massive)):
                progressbar.update(1)
                if (len(result_massive) == 0):
                    r0 = close_root
                else:
                    if (len(result_massive)==1):
                        r0 = result_massive[-1][1]
                    else:
                        r0=2*result_massive[-1][1]-result_massive[-2][1]
                try:
                    solved_root = Dispersion.fr(
                        self.subs(k, wavenumber_massive[p]).subs(parameters).subs(paramb),
                        variable, r0,
                    )
                except ConvergenceError as exc:
                    skipped += 1
                    logger.warning(
                        "Skipping wavenumber=%s (point %d): %s",
                        wavenumber_massive[p], p, exc,
                    )
                    continue
                result_massive.append([wavenumber_massive[p], solved_root])
                dc.append(solved_root / (2 * pi).evalf())
        if skipped:
            logger.warning(
                "calculation '%s': %d of %d points skipped due to convergence errors",
                name, skipped, len(wavenumber_massive),
            )
        if not result_massive:
            raise ConvergenceError(
                f"calculation '{name}': all {len(wavenumber_massive)} points "
                f"failed to converge — no results produced"
            )
        try:
            np.savetxt('disp_' + str(name) + '.csv', result_massive, delimiter=" ,")
        except OSError as exc:
            logger.error("Failed to save results to disp_%s.csv: %s", name, exc)
        return dc


def plotSetup():
    # labels and grid
    plt.ylabel('frequency, rad/Hz')
    plt.title('Dispersion characteristics')
    plt.grid()
    plt.xlabel('wavenumber, rad/m')
    return


# variables and parameters
var('omega, k1, k2, k,kf, m, a, epsilon1, epsilon2, epsilonf, c,af,H,M,gamma,omegaH,omegaM')
#base parameters for all structures
paramb = [(m, 1), (a, 400 * 10 ** -6), (epsilon1, 1), (epsilon2, 1500), (c, float(299792458))]
pf1 = [(af, 5 * 10 ** -6), (epsilonf, 14), (M, 1750), (H, 1500), (gamma, 2.8 * 10 ** 6)]

# dispersion law
k11 = (sqrt(k ** 2 - omega ** 2 * epsilon1 / c ** 2))
k22 = (sqrt(omega ** 2 * epsilon2 / c ** 2 - k ** 2))
# EMW in dielectric layer
DL = (k2 * a - atan(k1 / k2) - (m - 1) * (pi / 2))  # tan(k2*a)-k1/k2#
pfs = [(omegaH, 2 * pi * gamma * H), (omegaM, 2 * pi * gamma * M)]
mud = 1 + omegaM * omegaH / (omegaH ** 2 - omega ** 2)
mua = omega * omegaM / (omegaH ** 2 - omega ** 2)
mup = (mud ** 2 - mua ** 2) / mud
kf1 = (sqrt(omega ** 2 * epsilonf / c ** 2 * mup - k ** 2))
#ferrite in free space
DLF = 2 * kf * k1 * mud * (mud - mua) * (mud + mua) / (
        kf ** 2 * mud ** 2 + k ** 2 * mua ** 2 - k1 ** 2 * (mud ** 2 - mua ** 2) ** 2) - tan(kf * af)
#ferrite-ferroelectric dilayer
DLFF = 2 * kf * k1 * mup + (k1 ** 2 * mup ** 2 - kf ** 2 - k ** 2 * mua ** 2 / mud ** 2) * tan(af * kf) - tan(
    a * k2) * (kf / k2 * (k2 ** 2 - k1 ** 2) * mup + (
        kf ** 2 * k1 / k2 + (k * k1 / k2 * mua / mud + k2 * mup) * (k * mua / mud + k1 * mup)) * tan(af * kf))

def _safe_int(value):
    """Convert a sympy/numeric value to int, raising TypeError on failure."""
    try:
        return int(float(re(value)))
    except (TypeError, ValueError) as exc:
        raise TypeError(
            f"Cannot convert {value!r} to int for axis limits"
        ) from exc


def _save_csv(filename, data):
    """Write *data* to a CSV file, logging on failure instead of crashing."""
    try:
        np.savetxt(filename, data, delimiter=" ,")
    except OSError as exc:
        logger.error("Failed to save %s: %s", filename, exc)


def main():
    logging.basicConfig(level=logging.WARNING)

    print("dispersion equation:", DL.subs(k1, k11).subs(k2, k22))
    k0 = 600  # (2 * pi / (1.55 * 10 ** -6)).evalf()
    cc = (c / epsilon1 ** 0.5 * k0).subs(paramb).evalf()
    cf = sqrt(omegaH * (omegaM + omegaH)).subs(pfs).subs(pf1).evalf()  # (omegaM/2+omegaH).subs(pfs).subs(pf1).evalf()

    print(cf)
    # dispersion sub
    DDL = DL.subs(k1, k11).subs(k2, k22)
    DDLF = DLF.subs(kf, kf1).subs(k1, k11).subs(pfs)
    DDLFE = DLFF.subs(kf, kf1).subs(k1, k11).subs(k2, k22).subs(pfs)
    # check the root
    try:
        print("first root in THz:", (Dispersion.fr(DDL.subs(k, k0).subs(paramb),omega, cc) / (2 * pi) * 10 ** -12).evalf())
    except ConvergenceError as exc:
        logger.error("Root check DDL failed: %s", exc)
    try:
        print("first root in THz:", (Dispersion.fr(DDLF.subs(k, k0).subs(pf1).subs(paramb), omega, cc) / (2 * pi) * 10 ** -12).evalf())
    except ConvergenceError as exc:
        logger.error("Root check DDLF (cc) failed: %s", exc)
    try:
        print("first root in THz:", (Dispersion.fr(DDLF.subs(k, k0).subs(pf1).subs(paramb), omega, cf) / (2 * pi) * 10 ** -12).evalf())
    except ConvergenceError as exc:
        logger.error("Root check DDLF (cf) failed: %s", exc)

    # wave number
    kk = [float(kk) for kk in np.arange(k0, 500000, 5000)]
    print("number of points", len(kk))

    # light cone
    omega1 = [(c / sqrt(epsilon1) * kk).subs(paramb) for kk in kk]
    omega2 = [(c / sqrt(epsilon2) * kk).subs(paramb) for kk in kk]
    # calculation dispersion EMW for base dielectric layer
    c1 = (c / epsilon1 ** 0.5 * k).subs(k, kk[0]).subs(paramb).evalf()
    res0 = Dispersion.calculation(DDL, omega, kk, paramb, c1, 'm1')
    #plot results
    plt.plot(kk,res0,'g-',kk, omega1, 'c-', kk, omega2, 'b-')
    plotSetup()
    plt.show()
    # calculation of dispersion for dielectric with parameters pv1
    pv1 = [(a, 4 * 10 ** -6)]
    c2 = (c / epsilon1 ** 0.5 * k).subs(k, kk[0]).subs(pv1).subs(paramb).evalf()
    res1 = Dispersion.calculation(DDL, omega, kk, pv1, c2, 'm2')
    #plot results
    plt.plot(kk, res1, 'g-', kk, omega2, 'b-', kk, omega1, 'c-')
    plotSetup()
    plt.show()
    # calculation of dispersion for dielectric with parameters pv2
    pv2 = [(epsilon2, 1100)]
    c3 = (c / epsilon1 ** 0.5 * k).subs(k, kk[0]).subs(pv2).subs(paramb).evalf()
    res2 = Dispersion.calculation(DDL, omega, kk, pv2, c3, 'm3')
    omega3 = [(c / sqrt(epsilon2) * kk).subs(pv2).subs(paramb) for kk in kk]
    #plot results
    plt.plot(kk, res2, 'g--', kk, omega3, 'b--', kk, omega1, 'c-')
    plotSetup()
    plt.show()
    # calculation of dispersion for ferrite
    res3 = Dispersion.calculation(DDLF, omega, kk, pf1, cf, 'm4')
    plt.plot(kk, res3, 'r-', kk, omega1, 'c-')
    #plot results
    plt.axis([_safe_int(kk[0]), _safe_int(kk[-1]), _safe_int(res3[0]), _safe_int(res3[-1])])
    plotSetup()
    plt.show()
    # calculation of dispersion in ferrite-ferroelectric
    res4 = Dispersion.calculation(DDLFE, omega, kk, pf1, cf - 0.1 * 10 ** 9, 'm5')
    res5 = Dispersion.calculation(DDLFE, omega, kk, pf1, cf + 0.1 * 10 ** 9, 'm6')
    #plot results
    plt.plot(kk, res3, 'r-', kk, res4, 'b-', kk, res5, 'b-', kk, omega1, 'c-', kk, res2, 'g-')
    plt.axis([k0, 6000, 5.5*10**9, 6.7*10**9])
    plotSetup()
    plt.show()
    print("end of calculation")
    # save results for ORIGIN PRO
    _save_csv('disp_cone.csv', Dispersion.rearr(kk, omega1))
    _save_csv('disp_cone2.csv', Dispersion.rearr(kk, omega2))
    _save_csv('disp_cone3.csv', Dispersion.rearr(kk, omega3))


if __name__ == '__main__':
    main()