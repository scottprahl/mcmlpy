"""Read files written by version 2 of MCML."""

import numpy as np

from .mcml import MCML, read_N_floats, read_next_line, skip_to_line_after

__all__ = ["MCMLV2"]


class MCMLV2(MCML):
    """
    Contents of an .mco file from version 2 of MCML.

    The first and last layers are the media above and below the sample.  Results that
    depend on time are not read.

    Unlike version 1, `Rda` and `Tda` are divided by the cosine of the angle.

    Attributes:
        layer_name (list): Name of the medium in each layer.
        source_type (str): Type of source, pencil or isotropic.
        source_depth (float): Depth of the source (mm).
        dt (float): Size of a time bin (ps).
        ndt (int): Number of time bins.
        Abz (numpy.ndarray): Absorption of unscattered light as a function of depth (mm⁻¹).  This
            light is all at r=0 and is not in `Arz`.
        Tdr (numpy.ndarray): Diffuse transmittance as a function of radius (mm⁻²), also in `Ttr`.
        Tda (numpy.ndarray): Diffuse transmittance as a function of angle (sr⁻¹), also in `Tta`.
        Tdra (numpy.ndarray): Diffuse transmittance by angle and radius (mm⁻² sr⁻¹), also in `Ttra`.
    """

    magic = "mcmloA2.0"

    def clear(self):
        """Remove all data."""
        super().clear()
        self.layer_name = []
        self.source_type = "pencil"
        self.source_depth = 0
        self.dt = 0
        self.ndt = 1
        self.Abz = np.array([])
        self.Tdr = np.array([])
        self.Tda = np.array([])
        self.Tdra = np.array([])

    def __str__(self):
        """Describe the contents of the class."""
        s = super().__str__()
        s += "t_bins = %4d, " % self.ndt
        s += "dt = %.3f ps\n" % self.dt
        s += "\n"
        for i in range(self.num_layers):
            s += "layer %d: " % (i + 1)
            s += "%s\n" % self.layer_name[i]
            s += "    n=%5.3f " % self.n[i]
            s += "µa=%.2fmm⁻¹ " % self.mu_a[i]
            s += "µs=%.2fmm⁻¹ " % self.mu_s[i]
            s += "g=%.2f " % self.g[i]
            if np.isinf(self.d[i]):
                s += "d=infinite\n"
            else:
                s += "d=%.2fmm\n" % self.d[i]
        return s

    def read_layers(self, file):
        """Read the layer information from an open V2 .mco file."""
        media = {}
        while (s := read_next_line(file)) != "end":
            name, *values = s.split()
            media[name] = [float(x) for x in values]

        read_next_line(file)  # name of the file

        self.layer_name = []
        thickness = []
        while (s := read_next_line(file)) != "end":
            name, *values = s.split()
            self.layer_name.append(name)
            thickness.append(float(values[0]) * 10 if values else np.inf)  # cm to mm

        self.num_layers = len(self.layer_name)
        layers = np.array([media[name] for name in self.layer_name]).reshape(-1, 4)
        self.n = layers[:, 0]
        self.mu_a = layers[:, 1] / 10  # cm⁻¹ to mm⁻¹
        self.mu_s = layers[:, 2] / 10  # cm⁻¹ to mm⁻¹
        self.g = layers[:, 3]
        self.d = np.array(thickness)
        self.n_above = self.n[0]
        self.n_below = self.n[-1]

    def mu_a_at_depth(self):
        """Return the absorption coefficient at each depth in `z`."""
        bottom = np.cumsum(self.d[1:-1])
        layer = np.searchsorted(bottom, self.z, side="right")
        return self.mu_a[1:-1][np.minimum(layer, len(bottom) - 1)]

    def absorption(self):
        """
        Return all absorbed light for each depth (rows) and radius (columns) in mm⁻³.

        The absorption of unscattered light is added to the first radial bin, as in version 1.
        """
        total = self.Arz.copy()
        if len(total) and len(self.Abz):
            total[:, 0] += self.Abz / (np.pi * self.dr**2)
        return total

    def read(self, file):
        """Read an open V2 .mco file."""
        if not skip_to_line_after(file, "mcmli2.0"):
            raise ValueError("no mcmli2.0 section")
        self.read_layers(file)

        self.source_type = read_next_line(file)
        self.source_depth = float(read_next_line(file).split()[0]) * 10  # cm to mm

        dz, dr, self.dt = (float(x) for x in read_next_line(file).split())
        ndz, ndr, self.ndt, self.nda = (int(x) for x in read_next_line(file).split())
        self.set_grid(ndz, ndr, dz, dr)
        read_next_line(file)  # the results that were recorded
        self.photons = int(float(read_next_line(file).split()[0]))

        # left to do
        #   Rd_t    Rd_rt   Rd_at   Rd_rat
        #   Td_t    Td_rt   Td_at   Td_rat
        #   A_t     A_zt    A_rzt

        if not skip_to_line_after(file, "RAT"):
            raise ValueError("no RAT section")
        values = [float(read_next_line(file).split()[0]) for _ in range(6)]
        self.Rsp, self.Ru, self.Rd, self.absorbed, self.Tu, self.Td = values  # Ru includes Rsp
        self.Rt = self.Ru + self.Rd
        self.Tt = self.Tu + self.Td

        if skip_to_line_after(file, "Ab_z"):
            self.Abz = self.read_z(file)

        # the first occurrence of each name is in the list of what was recorded
        if skip_to_line_after(file, "A_z", occurrence=2):
            self.Az = self.read_z(file)
        if skip_to_line_after(file, "Rd_r", occurrence=2):
            self.Rdr = self.read_r(file)
        if skip_to_line_after(file, "Rd_a", occurrence=2):
            self.Rda = read_N_floats(file, self.nda)
        if skip_to_line_after(file, "Td_r", occurrence=2):
            self.Tdr = self.Ttr = self.read_r(file)
        if skip_to_line_after(file, "Td_a", occurrence=2):
            self.Tda = self.Tta = read_N_floats(file, self.nda)
        if skip_to_line_after(file, "A_rz", occurrence=2):
            self.Arz = self.read_rz(file)
        if skip_to_line_after(file, "Rd_ra", occurrence=2):
            self.Rdra = self.read_ra(file)
        if skip_to_line_after(file, "Td_ra", occurrence=2):
            self.Tdra = self.Ttra = self.read_ra(file)

    def add_plot_text(self, top=0.98):
        """Describe each layer on a plot."""
        self._plot_layers(self.layer_name, top)
