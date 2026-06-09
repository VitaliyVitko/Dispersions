import sys
import os

import numpy as np
from matplotlib import pyplot as plt
from sympy import pi, sqrt, tan, var

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from shared.solvers import find_real_root, calculate_dispersion
from shared.physics import wavenumber_components, dielectric_layer_dispersion, light_cone
from shared.plotting import setup_dispersion_plot
from shared.data_io import rearrange_arrays, save_dispersion_csv

# variables and parameters
var('omega, k1, k2, k, kf, m, a, epsilon1, epsilon2, epsilonf, c, af, H, M, gamma, omegaH, omegaM')

# base parameters for all structures
paramb = [(m, 1), (a, 400 * 10 ** -6), (epsilon1, 1), (epsilon2, 1500), (c, float(299792458))]
pf1 = [(af, 5 * 10 ** -6), (epsilonf, 14), (M, 1750), (H, 1500), (gamma, 2.8 * 10 ** 6)]

# wavenumber components (shared utility)
k11, k22 = wavenumber_components(k, omega, epsilon1, epsilon2, c)

# EMW in dielectric layer (shared utility)
DL = dielectric_layer_dispersion(k2, a, k1, m)

# ferrite parameters
pfs = [(omegaH, 2 * pi * gamma * H), (omegaM, 2 * pi * gamma * M)]
mud = 1 + omegaM * omegaH / (omegaH ** 2 - omega ** 2)
mua = omega * omegaM / (omegaH ** 2 - omega ** 2)
mup = (mud ** 2 - mua ** 2) / mud
kf1 = sqrt(omega ** 2 * epsilonf / c ** 2 * mup - k ** 2)

# ferrite in free space
DLF = (2 * kf * k1 * mud * (mud - mua) * (mud + mua)
       / (kf ** 2 * mud ** 2 + k ** 2 * mua ** 2
          - k1 ** 2 * (mud ** 2 - mua ** 2) ** 2)
       - tan(kf * af))

# ferrite-ferroelectric bilayer
DLFF = 2 * kf * k1 * mup + (k1 ** 2 * mup ** 2 - kf ** 2 - k ** 2 * mua ** 2 / mud ** 2) * tan(af * kf) - tan(
    a * k2) * (kf / k2 * (k2 ** 2 - k1 ** 2) * mup + (
        kf ** 2 * k1 / k2 + (k * k1 / k2 * mua / mud + k2 * mup) * (k * mua / mud + k1 * mup)) * tan(af * kf))

print("dispersion equation:", DL.subs(k1, k11).subs(k2, k22))
k0 = 600
cc = (c / epsilon1 ** 0.5 * k0).subs(paramb).evalf()
cf = sqrt(omegaH * (omegaM + omegaH)).subs(pfs).subs(pf1).evalf()

print(cf)

# dispersion substitutions
DDL = DL.subs(k1, k11).subs(k2, k22)
DDLF = DLF.subs(kf, kf1).subs(k1, k11).subs(pfs)
DDLFE = DLFF.subs(kf, kf1).subs(k1, k11).subs(k2, k22).subs(pfs)

# check the root
root_dl = find_real_root(DDL.subs(k, k0).subs(paramb), omega, cc)
print("first root in THz:", (root_dl / (2 * pi) * 10 ** -12).evalf())
root_dlf1 = find_real_root(DDLF.subs(k, k0).subs(pf1).subs(paramb), omega, cc)
print("first root in THz:", (root_dlf1 / (2 * pi) * 10 ** -12).evalf())
root_dlf2 = find_real_root(DDLF.subs(k, k0).subs(pf1).subs(paramb), omega, cf)
print("first root in THz:", (root_dlf2 / (2 * pi) * 10 ** -12).evalf())

# wave number
kk = [float(kk) for kk in np.arange(k0, 500000, 5000)]
print("number of points", len(kk))

# light cone (shared utility)
omega1 = light_cone(c, epsilon1, kk, paramb)
omega2 = light_cone(c, epsilon2, kk, paramb)

# calculation dispersion EMW for base dielectric layer
c1 = (c / epsilon1 ** 0.5 * k).subs(k, kk[0]).subs(paramb).evalf()
res0 = calculate_dispersion(DDL, omega, kk, paramb, paramb, c1, name='m1', k_symbol=k)

# plot results
plt.plot(kk, res0, 'g-', kk, omega1, 'c-', kk, omega2, 'b-')
setup_dispersion_plot()
plt.show()

# calculation of dispersion for dielectric with parameters pv1
pv1 = [(a, 4 * 10 ** -6)]
c2 = (c / epsilon1 ** 0.5 * k).subs(k, kk[0]).subs(pv1).subs(paramb).evalf()
res1 = calculate_dispersion(DDL, omega, kk, pv1, paramb, c2, name='m2', k_symbol=k)

# plot results
plt.plot(kk, res1, 'g-', kk, omega2, 'b-', kk, omega1, 'c-')
setup_dispersion_plot()
plt.show()

# calculation of dispersion for dielectric with parameters pv2
pv2 = [(epsilon2, 1100)]
c3 = (c / epsilon1 ** 0.5 * k).subs(k, kk[0]).subs(pv2).subs(paramb).evalf()
res2 = calculate_dispersion(DDL, omega, kk, pv2, paramb, c3, name='m3', k_symbol=k)
omega3 = light_cone(c, epsilon2, kk, pv2 + paramb)

# plot results
plt.plot(kk, res2, 'g--', kk, omega3, 'b--', kk, omega1, 'c-')
setup_dispersion_plot()
plt.show()

# calculation of dispersion for ferrite
res3 = calculate_dispersion(DDLF, omega, kk, pf1, paramb, cf, name='m4', k_symbol=k)
plt.plot(kk, res3, 'r-', kk, omega1, 'c-')
plt.axis([int(kk[0]), int(kk[len(kk) - 1]), int(res3[0]), int(res3[len(kk) - 1])])
setup_dispersion_plot()
plt.show()

# calculation of dispersion in ferrite-ferroelectric
res4 = calculate_dispersion(DDLFE, omega, kk, pf1, paramb, cf - 0.1 * 10 ** 9, name='m5', k_symbol=k)
res5 = calculate_dispersion(DDLFE, omega, kk, pf1, paramb, cf + 0.1 * 10 ** 9, name='m6', k_symbol=k)

# plot results
plt.plot(kk, res3, 'r-', kk, res4, 'b-', kk, res5, 'b-', kk, omega1, 'c-', kk, res2, 'g-')
plt.axis([k0, 6000, 5.5 * 10 ** 9, 6.7 * 10 ** 9])
setup_dispersion_plot()
plt.show()
print("end of calculation")

# save results for ORIGIN PRO
save_dispersion_csv('cone', rearrange_arrays(kk, omega1))
save_dispersion_csv('cone2', rearrange_arrays(kk, omega2))
save_dispersion_csv('cone3', rearrange_arrays(kk, omega3))
