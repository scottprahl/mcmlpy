"""Read files written by version 1 of MCML."""

import numpy as np

from .mcml import MCML, read_N_floats, read_next_line, skip_to_line_after

__all__ = ["MCMLV1"]


class MCMLV1(MCML):
    """
    Contents of an .mco file from version 1 of MCML.

    Version 1 does not separate scattered and unscattered transmission.  Both are in `Td`,
    and `Tu` is always zero.
    """

    magic = "A1"

    def __str__(self):
        """Describe the contents of the class."""
        s = super().__str__() + self._sample_text()
        s += "below:\n"
        s += "    n=%5.3f\n" % self.n_below
        return s

    def read_layers(self, file):
        """Read the layer information from an open V1 .mco file."""
        self.num_layers = int(read_next_line(file))
        self.n_above = float(read_next_line(file))
        layers = np.array([read_N_floats(file, 5) for _ in range(self.num_layers)]).reshape(-1, 5)
        self.n = layers[:, 0]
        self.mu_a = layers[:, 1] / 10  # cm⁻¹ to mm⁻¹
        self.mu_s = layers[:, 2] / 10  # cm⁻¹ to mm⁻¹
        self.g = layers[:, 3]
        self.d = layers[:, 4] * 10  # cm to mm
        self.n_below = float(read_next_line(file))

    def read(self, file):
        """Read an open V1 .mco file."""
        if not skip_to_line_after(file, "InParm"):
            raise ValueError("no InParm section")
        read_next_line(file)  # name of the file
        self.photons = int(float(read_next_line(file)))
        dz, dr = read_N_floats(file, 2)
        ndz, ndr, nda = (int(x) for x in read_next_line(file).split())
        self.set_grid(ndz, ndr, dz, dr)
        self.nda = nda
        self.read_layers(file)

        if not skip_to_line_after(file, "RAT"):
            raise ValueError("no RAT section")
        self.Rsp, self.Rd, self.absorbed, self.Td = (float(x) for x in read_N_floats(file, 4))
        self.Ru = self.Rsp
        self.Rt = self.Rd + self.Ru
        self.Tt = self.Td

        if skip_to_line_after(file, "A_z"):
            self.Az = self.read_z(file)
        if skip_to_line_after(file, "Rd_r"):
            self.Rdr = self.read_r(file)
        if skip_to_line_after(file, "Rd_a"):
            self.Rda = read_N_floats(file, self.nda)
        if skip_to_line_after(file, "Tt_r"):
            self.Ttr = self.read_r(file)
        if skip_to_line_after(file, "Tt_a"):
            self.Tta = read_N_floats(file, self.nda)
        if skip_to_line_after(file, "A_rz"):
            self.Arz = self.read_rz(file)
        if skip_to_line_after(file, "Rd_ra"):
            self.Rdra = self.read_ra(file)
        if skip_to_line_after(file, "Tt_ra"):
            self.Ttra = self.read_ra(file)

    def add_plot_text(self, top=0.98):
        """Describe each layer on a plot."""
        self._plot_layers([str(i + 1) for i in range(self.num_layers)], top)
