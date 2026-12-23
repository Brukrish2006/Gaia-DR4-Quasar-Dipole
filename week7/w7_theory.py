"""Linear-theory LCDM clustering dipole of a source sample (PREREG_week7.md D(i)).

C_1 = (2/pi) int dk k^2 P(k) W_1(k)^2,  W_1(k) = int dz n(z) b(z) D(z) j_1(k chi(z)),
with exact spherical Bessel functions (no Limber), Eisenstein & Hu (1998) no-wiggle transfer
function, Planck-like parameters and sigma_8 = 0.81. The root-mean-square dipole amplitude is
D_rms = sqrt(9 C_1 / (4 pi)); one Cartesian component (e.g. along the CMB) has
sigma = D_rms / sqrt(3).
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.special import spherical_jn

OM, OB, H, NS, S8 = 0.31, 0.049, 0.677, 0.965, 0.81
C_KMS = 299792.458


def _E(z):
    return np.sqrt(OM * (1 + z) ** 3 + 1 - OM)


def growth(z):
    def g(zz):
        a = 1 / (1 + zz)
        om = OM / (OM + (1 - OM) * a ** 3)
        ol = 1 - om
        return 2.5 * om / (om ** (4 / 7) - ol + (1 + om / 2) * (1 + ol / 70)) * a
    return g(np.asarray(z, float)) / g(0.0)


def T_eh(k):
    wm, wb, fb = OM * H ** 2, OB * H ** 2, OB / OM
    s = 44.5 * np.log(9.83 / wm) / np.sqrt(1 + 10 * wb ** 0.75)
    ag = 1 - 0.328 * np.log(431 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb ** 2
    gam = OM * H * (ag + (1 - ag) / (1 + (0.43 * k * H * s) ** 4))
    q = k * (2.7255 / 2.7) ** 2 / gam
    L0 = np.log(2 * np.e + 1.8 * q)
    C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q ** 2)


def _pk_unnorm(k):
    return k ** NS * T_eh(k) ** 2


def _sigma8_unnorm():
    def integrand(lk):
        k = np.exp(lk)
        x = 8.0 * k
        w = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
        return k ** 3 * _pk_unnorm(k) * w ** 2 / (2 * np.pi ** 2)
    return np.sqrt(quad(integrand, np.log(1e-5), np.log(50), limit=400)[0])


_AMP = (S8 / _sigma8_unnorm()) ** 2


def pk(k):
    """Linear P(k) at z = 0 in (Mpc/h)^3, k in h/Mpc."""
    return _AMP * _pk_unnorm(k)


def bias_qso(z):
    """Laurent et al. (2017) quasar bias."""
    return 0.278 * ((1 + z) ** 2 - 6.565) + 2.393


def clustering_dipole(z_samples=None, nz=None, zgrid=None, bias=bias_qso, kmin=1e-4, kmax=0.3, nk=1500):
    """Either z_samples (redshifts of the sources) or (zgrid, nz). Returns C_1 and D_rms."""
    if z_samples is not None:
        z_samples = np.asarray(z_samples, float)
        z_samples = z_samples[np.isfinite(z_samples) & (z_samples > 0)]
        zmax = np.quantile(z_samples, 0.999) + 0.1
        zgrid = np.linspace(1e-3, zmax, 4000)
        h, e = np.histogram(z_samples, bins=np.linspace(0, zmax, 201), density=True)
        nz = np.interp(zgrid, 0.5 * (e[1:] + e[:-1]), h, left=0, right=0)
    nz = nz / np.trapezoid(nz, zgrid)
    chi = cumulative_trapezoid(C_KMS / (100.0 * _E(zgrid)), zgrid, initial=0.0)       # Mpc/h
    chi += (C_KMS / 100.0) * zgrid[0]                                                     # first sliver
    wz = nz * bias(zgrid) * growth(zgrid)
    ks = np.logspace(np.log10(kmin), np.log10(kmax), nk)
    W = np.array([np.trapezoid(wz * spherical_jn(1, k * chi), zgrid) for k in ks])
    C1 = (2 / np.pi) * np.trapezoid(ks ** 2 * pk(ks) * W ** 2, ks)
    return {"C1": float(C1), "D_rms": float(np.sqrt(9 * C1 / (4 * np.pi))),
            "sigma_component": float(np.sqrt(3 * C1 / (4 * np.pi)))}
