"""
Code shared by the readers of MCML and mcsub files.

The files use centimeters.  Everything is converted to millimeters when it is read.
"""

import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors
from matplotlib.ticker import FuncFormatter
from mpl_toolkits.axes_grid1 import make_axes_locatable

__all__ = ["read_N_floats", "skip_to_line_after", "read_next_line", "MCML"]


def read_next_line(fp):
    """
    Return the next line that is not blank or a comment.

    Comments and extra whitespace are removed.

    Args:
        fp (file object): The file pointer of an open file.

    Returns:
        str: the contents of the line

    Raises:
        ValueError: if there are no more lines
    """
    for line in iter(fp.readline, ""):
        line = " ".join(line.split("#", 1)[0].split())
        if line:
            return line
    raise ValueError("unexpected end of file")


def read_N_floats(file, N):
    """
    Read numbers that may be spread over many lines.

    Any numbers left on the last line that is read are skipped.

    Args:
        file (file object): The file pointer of an open file.
        N (int): how many numbers to read

    Returns:
        numpy.ndarray: array of N numbers

    Raises:
        ValueError: if there are too few numbers
    """
    values = []
    while len(values) < N:
        values.extend(float(x) for x in read_next_line(file).split())
    return np.array(values[:N], dtype=float)


def skip_to_line_after(fp, target, occurrence=1):
    """
    Move to the line immediately after the one containing the target.

    The search starts at the beginning of the file.  The target must be a whole word, so
    ``Rd_r`` does not match ``Rd_ra``.  Anything after '#' is a comment and ignored.

    Args:
        fp (file object): The file pointer of an open file.
        target (str): The word to search for within the file.
        occurrence (int, optional): The number of lines with the target to find before stopping.

    Returns:
        True if the target is found the specified number of times. False otherwise
    """
    fp.seek(0)
    pattern = re.compile(r"(?<!\S)" + re.escape(target) + r"(?!\S)")
    count = 0
    for line in iter(fp.readline, ""):
        if pattern.search(line.split("#", 1)[0]):
            count += 1
            if count == occurrence:
                return True
    return False


def axial_centers(n, width):
    """Return the depth of the center of all but the last of n bins, or of the only bin."""
    return (np.arange(max(n - 1, 1)) + 0.5) * width


def radial_centers(n, width):
    """
    Return the radius of the center of all but the last of n bins, or of the only bin.

    The first bin is a disk with its center at 0.  The others are rings, and the center is
    halfway between the inner and outer edges.
    """
    r = axial_centers(n, width)
    r[0] = 0
    return r


def drop_last(x):
    """Remove the last value along the last axis, unless it is the only one."""
    return x[..., :-1] if x.shape[-1] > 1 else x


class MCML:
    """
    A class to import output from the MCML program.

    This is a super class for MCMLV1, MCMLV2, and MCSub.

    Light that is beyond the edge of the grid is recorded in the last bin, so its value is
    not meaningful.  The last radial and last axial bins are therefore left out of `r`, `z`,
    and all the arrays, unless there is only one bin.

    Attributes:
        magic (str): Identifier for the file format.
        photons (int): Number of photon packets used in the simulation.
        dz (float): Thickness of the grid layers in the z-direction (mm).
        dr (float): Radial resolution of the grid (mm).
        ndz (int): Number of divisions in the z-direction in the file.
        ndr (int): Number of divisions in the radial direction in the file.
        nda (int): Number of angular divisions.
        num_layers (int): Number of layers in the tissue.
        n_above (float): Refractive index of the environment above the tissue.
        n (numpy.ndarray): Refractive indices of the tissue layers.
        mu_a (numpy.ndarray): Absorption coefficients of the tissue layers (in mm⁻¹).
        mu_s (numpy.ndarray): Scattering coefficients of the tissue layers (in mm⁻¹).
        g (numpy.ndarray): Anisotropy factors of the tissue layers.
        d (numpy.ndarray): Thicknesses of each tissue layer (in mm).
        n_below (float): Refractive index below the tissue.
        Rsp (float): Specular reflectance at the interface (dimensionless).
        Rd (float): Diffuse reflectance.
        Ru (float): Unscattered reflectance.
        Rt (float): Total reflectance.
        Td (float): Diffuse transmittance.
        Tu (float): Unscattered transmittance.
        Tt (float): Total transmittance.
        absorbed (float): Fraction of the light that is absorbed.
        r (numpy.ndarray): Radius of the center of each radial bin (mm).  The first bin is a disk, so
            its center is at 0.  The next bins are rings with centers at 1.5 dr, 2.5 dr, ...
        z (numpy.ndarray): Depth of the center of each axial bin (mm).
        Az (numpy.ndarray): Absorption as a function of depth (mm⁻¹).
        Rdr (numpy.ndarray): Diffuse reflectance as a function of radius (mm⁻²).
        Rda (numpy.ndarray): Diffuse reflectance as a function of angle (sr⁻¹).
        Ttr (numpy.ndarray): Transmittance as a function of radius (mm⁻²).
        Tta (numpy.ndarray): Transmittance as a function of angle (sr⁻¹).
        Arz (numpy.ndarray): Absorption as a function of depth (rows) and radius (columns) (mm⁻³).
        Rdra (numpy.ndarray): Diffuse reflectance by angle (rows) and radius (columns) (mm⁻² sr⁻¹).
        Ttra (numpy.ndarray): Transmittance by angle (rows) and radius (columns) (mm⁻² sr⁻¹).
    """

    magic = ""

    def __init__(self):
        """Create an object with no data."""
        self.clear()

    def clear(self):
        """Remove all data."""
        self.photons = 0
        self.ndz = 0
        self.ndr = 0
        self.nda = 0
        self.num_layers = 0

        self.dz = 0
        self.dr = 0

        self.r = np.array([])
        self.z = np.array([])

        self.n_above = 1
        self.n = np.array([])
        self.mu_a = np.array([])
        self.mu_s = np.array([])
        self.g = np.array([])
        self.d = np.array([])
        self.n_below = 1

        self.Rsp = 0
        self.Ru = 0
        self.Rd = 0
        self.Rt = 0
        self.Tu = 0
        self.Td = 0
        self.Tt = 0
        self.absorbed = 0
        self.Az = np.array([])
        self.Rdr = np.array([])
        self.Rda = np.array([])
        self.Ttr = np.array([])
        self.Tta = np.array([])
        self.Arz = np.array([])
        self.Rdra = np.array([])
        self.Ttra = np.array([])

    def verify_magic(self, fp):
        """Verify that the file's initial bytes match the 'magic' attribute of the class."""
        fp.seek(0)
        chunk = fp.read(len(self.magic))
        fp.seek(0)
        return chunk == self.magic

    def init_from_file(self, fname):
        """
        Replace all data with the contents of a file.

        Args:
            fname (str or Path): name of the file

        Raises:
            OSError: if the file cannot be opened
            ValueError: if the file has a different format or is incomplete
        """
        with open(fname, "r", encoding="utf-8") as file:
            if not self.verify_magic(file):
                raise ValueError(f"{fname} does not start with '{self.magic}', so {type(self).__name__} cannot read it")
            self.clear()
            try:
                self.read(file)
            except (ValueError, IndexError, KeyError) as error:
                self.clear()
                raise ValueError(f"{type(self).__name__} cannot read {fname}: {error}") from error

    def read(self, file):
        """Read an open file."""
        raise NotImplementedError("use MCMLV1, MCMLV2, or MCSub to read a file")

    def set_grid(self, ndz, ndr, dz_cm, dr_cm):
        """
        Set the size of the grid, and find the centers of the bins.

        Args:
            ndz (int): number of axial bins
            ndr (int): number of radial bins
            dz_cm (float): size of an axial bin in cm
            dr_cm (float): size of a radial bin in cm
        """
        self.ndz = ndz
        self.ndr = ndr
        self.dz = dz_cm * 10
        self.dr = dr_cm * 10
        self.z = axial_centers(ndz, self.dz)
        self.r = radial_centers(ndr, self.dr)

    def read_z(self, file):
        """Read values for each depth, and convert from cm⁻¹ to mm⁻¹."""
        return drop_last(read_N_floats(file, self.ndz)) / 10

    def read_r(self, file):
        """Read values for each radius, and convert from cm⁻² to mm⁻²."""
        return drop_last(read_N_floats(file, self.ndr)) / 100

    def read_rz(self, file):
        """Read values for each radius and depth, and convert from cm⁻³ to mm⁻³."""
        values = drop_last(read_N_floats(file, self.ndr * self.ndz).reshape(self.ndr, self.ndz))
        return drop_last(values.T) / 1000

    def read_ra(self, file):
        """Read values for each radius and angle, and convert from cm⁻² to mm⁻²."""
        return drop_last(read_N_floats(file, self.ndr * self.nda).reshape(self.ndr, self.nda).T) / 100

    def mu_a_at_depth(self):
        """Return the absorption coefficient at each depth in `z`."""
        layer = np.searchsorted(np.cumsum(self.d), self.z, side="right")
        return self.mu_a[np.minimum(layer, len(self.mu_a) - 1)]

    def absorption(self):
        """Return all absorbed light for each depth (rows) and radius (columns) in mm⁻³."""
        return self.Arz

    def fluence(self):
        """
        Find the fluence rate for 1W of incident light.

        MCML records absorbed light, which is the fluence rate times the absorption
        coefficient.  The fluence rate in a layer without absorption is therefore
        unknown, and is `nan`.

        Returns:
            numpy.ndarray: fluence rate in W/mm² for each depth (rows) and radius (columns)
        """
        absorption = self.absorption()
        if len(absorption) == 0:
            return np.array([])
        mu_a = self.mu_a_at_depth().astype(float)
        mu_a[mu_a == 0] = np.nan
        return absorption / mu_a[:, np.newaxis]

    def __str__(self):
        """Describe the contents of the class."""
        s = ""
        s += "photons       = %d\n" % self.photons
        s += "\n"
        s += "R_unscattered = %8.5f\n" % self.Ru
        s += "R_scattered   = %8.5f\n" % self.Rd
        s += "R_total       = %8.5f\n" % (self.Rd + self.Ru)
        s += "T_unscattered = %8.5f\n" % self.Tu
        s += "T_scattered   = %8.5f\n" % self.Td
        s += "T_total       = %8.5f\n" % (self.Td + self.Tu)
        s += "Absorbed      = %8.5f\n" % self.absorbed
        s += "Total         = %8.5f\n" % (self.Rd + self.Ru + self.Td + self.Tu + self.absorbed)
        s += "\n"
        s += "r_bins = %4d, " % self.ndr
        s += "dr = %.3f mm\n" % self.dr
        s += "z_bins = %4d, " % self.ndz
        s += "dz = %.3f mm\n" % self.dz
        return s

    def add_plot_text(self, top=0.98):
        """
        Describe the sample on a plot, if the class has a description.

        Args:
            top (float): height of the first line as a fraction of the height of the plot
        """

    def _sample_text(self):
        """Describe the medium above and the layers."""
        s = "\nabove:\n"
        s += "    n=%5.3f\n" % self.n_above
        for i in range(self.num_layers):
            s += "layer %d:\n" % (i + 1)
            s += "    n=%5.3f " % self.n[i]
            s += "mu_a=%.2f mm⁻¹ " % self.mu_a[i]
            s += "mu_s=%.2f mm⁻¹ " % self.mu_s[i]
            s += "g=%.2f " % self.g[i]
            s += "d=infinite\n" if np.isinf(self.d[i]) else "d=%.2f mm\n" % self.d[i]
        return s

    def _plot_layers(self, labels, top):
        """Write the properties of each layer in the upper right corner of a plot."""
        for i, label in enumerate(labels):
            s = "%s: " % label
            s += r"$\mu_a$=%.2f " % self.mu_a[i]
            s += r"$\mu_s$=%.2f " % self.mu_s[i]
            s += r"g=%.2f " % self.g[i]
            s += r"d=%.2f" % self.d[i]
            plt.text(0.98, top - 0.06 * i, s, ha="right", va="top", transform=plt.gca().transAxes, fontsize=8)

    def _plot_radial(self, values, ylabel):
        """Plot values on both sides of the center of the beam."""
        plt.figure(figsize=(8, 4.5))
        r = np.concatenate((-self.r[:0:-1], self.r))
        plt.plot(r, np.concatenate((values[:0:-1], values)), "ob", markersize=2)
        plt.xlabel("Radius (mm)")
        plt.ylabel(ylabel)
        plt.title("1W incident beam")
        self.add_plot_text()

    def plot_reflectance(self):
        """
        Plot the radial distribution of diffuse reflectance.

        This method generates a plot of the diffuse reflected excitance (W/mm²)
        as a function of the radius from the center of the incident light.
        The reflectance data (`Rdr`) and the corresponding
        radial positions (`r`) are used to create the plot.

        After calling, follow with plt.show()
        """
        if len(self.Rdr) == 0:
            print("No valid reflection array")
            return
        self._plot_radial(self.Rdr, "Reflected Excitance (W/mm²)")

    def plot_transmittance(self):
        """
        Plot the radial distribution of transmission.

        This method generates a plot of the transmitted excitance (W/mm²)
        as a function of the radius from the center of the incident light.
        The transmittance data (`Ttr`) and the corresponding
        radial positions (`r`) are used to create the plot.

        After calling, follow with plt.show()
        """
        if len(self.Ttr) == 0:
            print("No valid transmission array")
            return
        self._plot_radial(self.Ttr, "Transmitted Excitance (W/mm²)")

    def plot_1D_z_fluence(self):
        """
        Plot the fluence rate (W/mm²) at the center of the beam as a function of depth.

        After calling, follow with plt.show()
        """
        fluence = self.fluence()
        if len(fluence) == 0:
            print("No valid Arz array")
            return

        plt.figure(figsize=(8, 4.5))
        plt.plot(self.z, fluence[:, 0], "ob", markersize=2)
        plt.xlabel("Depth (mm)")
        plt.ylabel("Fluence Rate (W/mm²)")
        plt.title("1W incident beam")
        self.add_plot_text()

    def plot_fluence(self, min_val=1e-8):
        """
        Plot the fluence rate (W/mm²) as a function of depth and radius.

        After calling, follow with plt.show()

        Args:
            min_val (float): smaller values are black
        """
        fluence = self.fluence()
        if len(fluence) == 0:
            print("No valid Arz absorption matrix")
            return

        rows, cols = fluence.shape
        # handle 1D cases
        if cols == 1:
            self.plot_1D_z_fluence()
            return

        if rows == 1:
            print("Fluence only has one row")
            return

        # bins on both sides of the center
        both = np.ma.masked_invalid(np.hstack((fluence[:, ::-1], fluence)))
        log_fluence = np.ma.log10(np.ma.masked_less(both, min_val))
        depth = rows * self.dz
        extent = [-cols * self.dr, cols * self.dr, depth, 0]

        cmap = plt.get_cmap("gist_ncar").with_extremes(bad="black")  # color for masked values

        _, ax = plt.subplots(figsize=(8, 4.5))
        im = ax.imshow(
            log_fluence,
            extent=extent,
            aspect="auto",
            cmap=cmap,
            interpolation="none",
            norm=colors.Normalize(vmin=np.log10(min_val), vmax=log_fluence.max()),
        )
        plt.title("Fluence Rate [W/mm²]")
        plt.xlabel("r (mm)")
        plt.ylabel("z (mm)")
        plt.ylim(depth, -0.1 * depth)
        self.add_plot_text(0.9)

        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="3%", pad=0.05)
        plt.colorbar(im, cax=cax, format=FuncFormatter(lambda x, _: r"$10^{%g}$" % x))
