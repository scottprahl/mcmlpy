"""Generate the image in README.rst, using the code shown there."""

from pathlib import Path

import matplotlib.pyplot as plt

from mcmlpy import MCMLV2

DOCS = Path(__file__).resolve().parent.parent

run = MCMLV2()
run.init_from_file(DOCS / "data" / "sample2.mco")
run.plot_fluence(min_val=1e-4)
plt.savefig(DOCS / "images" / "fluence.png", dpi=150, bbox_inches="tight")
plt.close()
