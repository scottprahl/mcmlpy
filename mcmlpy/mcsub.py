"""Read files written by the mcsub program."""

import matplotlib.pyplot as plt
import numpy as np

from .mcml import MCML, drop_last

__all__ = ["MCSub"]


class MCSub(MCML):
    """
    Contents of an output file from the mcsub program.

    The sample is a single infinitely thick layer.  mcsub records the fluence rate instead
    of the absorbed light, so `Arz` is the fluence rate (W/mm²) for 1W of incident light.

    Attributes:
        mcflag (int): Type of beam: 0 is flat, 1 is Gaussian, and others are isotropic.
        beam_radius (float): Radius of the beam at the surface (mm).
        beam_waist (float): 1/e² radius at the focus of a Gaussian beam (mm).
        x_source (float): Position of an isotropic source (mm).
        y_source (float): Position of an isotropic source (mm).
        z_source (float): Depth of an isotropic source or of the focus (mm).
    """

    def __init__(
        self,
        mu_a=0,
        mu_s=0,
        g=0,
        n_tissue=1,
        n_above=1,
        mcflag=0,
        beam_radius=0,
        beam_waist=0,
        x_source=0,
        y_source=0,
        z_source=0,
        rbins=1,
        zbins=1,
        dr=0.1,
        dz=0.1,
        photons=100000,
        r_specular=0,
        absorbed=0,
        escaping=0,
        refl=None,
        fluence=None,
        z=None,
        r=None,
    ):
        """
        Create an object from known values, in mm.

        Args:
            mu_a (float): absorption coefficient (mm⁻¹)
            mu_s (float): scattering coefficient (mm⁻¹)
            g (float): scattering anisotropy
            n_tissue (float): index of refraction of the sample
            n_above (float): index of refraction above the sample
            mcflag (int): type of beam: 0 is flat, 1 is Gaussian, and others are isotropic
            beam_radius (float): radius of the beam at the surface (mm)
            beam_waist (float): radius at the focus of a Gaussian beam (mm)
            x_source (float): position of an isotropic source (mm)
            y_source (float): position of an isotropic source (mm)
            z_source (float): depth of an isotropic source or of the focus (mm)
            rbins (int): number of radial bins
            zbins (int): number of axial bins
            dr (float): size of a radial bin (mm)
            dz (float): size of an axial bin (mm)
            photons (int): number of photons
            r_specular (float): specular reflectance
            absorbed (float): fraction of light absorbed
            escaping (float): diffuse reflectance
            refl (numpy.ndarray): reflectance for each radius (mm⁻²)
            fluence (numpy.ndarray): fluence rate for each depth and radius (W/mm²)
            z (numpy.ndarray): depth of each row of `fluence` (mm)
            r (numpy.ndarray): radius of each column of `fluence` (mm)
        """
        super().__init__()
        self.n_above = n_above
        self.num_layers = 1
        self.mu_a = np.array([mu_a], dtype=float)
        self.mu_s = np.array([mu_s], dtype=float)
        self.g = np.array([g], dtype=float)
        self.n = np.array([n_tissue], dtype=float)
        self.d = np.array([np.inf])
        self.mcflag = int(mcflag)
        self.beam_radius = beam_radius
        self.beam_waist = beam_waist
        self.x_source = x_source
        self.y_source = y_source
        self.z_source = z_source
        self.set_grid(int(zbins), int(rbins), dz / 10, dr / 10)
        self.photons = int(photons)
        self.Rsp = self.Ru = r_specular
        self.absorbed = absorbed
        self.Rd = escaping
        self.Rt = self.Ru + self.Rd
        self.Rdr = np.array([]) if refl is None else np.asarray(refl)
        self.Arz = np.array([]) if fluence is None else np.asarray(fluence)
        self.z = self.z if z is None else np.asarray(z)
        self.r = self.r if r is None else np.asarray(r)

    def clear(self):
        """Remove all data."""
        super().clear()
        self.mcflag = 0
        self.beam_radius = 0
        self.beam_waist = 0
        self.x_source = 0
        self.y_source = 0
        self.z_source = 0

    def fluence(self):
        """Return the fluence rate in W/mm² for each depth (rows) and radius (columns)."""
        return self.Arz

    def read(self, file):
        """Read an open mcsub file."""
        params = []
        for _ in range(19):
            params.append(float(file.readline().split("\t")[0]))

        self.num_layers = 1
        self.mu_a = np.array([params[0] / 10])  # cm⁻¹ to mm⁻¹
        self.mu_s = np.array([params[1] / 10])  # cm⁻¹ to mm⁻¹
        self.g = np.array([params[2]])
        self.n = np.array([params[3]])
        self.d = np.array([np.inf])
        self.n_above = params[4]
        self.mcflag = int(params[5])
        # cm to mm
        self.beam_radius, self.beam_waist, self.x_source, self.y_source, self.z_source = (10 * x for x in params[6:11])
        self.set_grid(int(params[12]), int(params[11]), params[14], params[13])
        self.photons = int(params[15])
        self.Rsp = self.Ru = params[16]
        self.absorbed = params[17]
        self.Rd = params[18]
        self.Rt = self.Rd + self.Ru

        # The rest is a table.  The first row is the radius and the first column is the depth
        table = np.genfromtxt(file)
        if table.shape != (self.ndz + 2, self.ndr + 1):
            raise ValueError(f"expected {self.ndz} depths and {self.ndr} radii, but the table is {table.shape}")
        self.Rdr = drop_last(table[1, 1:]) / 100  # cm⁻² to mm⁻²
        self.Arz = drop_last(drop_last(table[2:, 1:]).T).T / 100  # cm⁻² to mm⁻²

    def __str__(self):
        """Describe the contents of the class."""
        s = super().__str__() + self._sample_text()
        s += "\n"

        if self.mcflag == 0:
            s += "flat top beam radius = %g mm\n" % self.beam_radius
        elif self.mcflag == 1:
            s += "Gaussian 1/e² surface radius = %g mm\n" % self.beam_radius
            s += "Gaussian 1/e²   focus radius = %g mm\n" % self.beam_waist
            s += "                focus  depth = %g mm\n" % self.z_source
        else:
            s += "isotropic source at = (%g, %g, %g) mm\n" % (self.x_source, self.y_source, self.z_source)
        return s

    def add_plot_text(self, top=0.95):
        """Describe the sample on a plot."""
        dv = 0.06
        v = top
        s = r"$\mu_s$ = %.2f mm⁻¹" % self.mu_s[0]
        plt.text(0.95, v, s, ha="right", va="top", transform=plt.gca().transAxes)
        s = r"$\mu_a$ = %.2f mm⁻¹" % self.mu_a[0]
        plt.text(0.95, v - dv, s, ha="right", va="top", transform=plt.gca().transAxes)
        s = r"g = %.3f" % self.g[0]
        plt.text(0.95, v - 2 * dv, s, ha="right", va="top", transform=plt.gca().transAxes)
        s = r"n$_{tissue}$ = %.3f" % self.n[0]
        plt.text(0.95, v - 3 * dv, s, ha="right", va="top", transform=plt.gca().transAxes)
        s = r"n$_{env}$ = %.3f" % self.n_above
        plt.text(0.95, v - 4 * dv, s, ha="right", va="top", transform=plt.gca().transAxes)
