"""Competitive neutral amino-acid antiport in the live HeLa projection."""

import csv

import numpy as np

from .network import EXT, J
from .routes import ASCT
from .units import DATA, INDEX, Q


class ASCT2:
    """Concentration-driven exchange, independent of the synthesis target.

    A measured carrier can release amino acids even when the optimizer
    would never pay to export them. Use the five-substrate approximation
    in transport_data. Half-saturation constants are transferred from
    Gauthier-Coles et al., doi:10.1038/s41467-021-25563-x, in mM here.
    """

    def __init__(self, network):
        with (DATA / "transport_data/jdfc_asct2.csv").open() as f:
            rows = list(csv.DictReader(f))
        names = [r["amino_acid"] for r in rows]
        self.kout = np.array([float(r["external_Km_uM"]) for r in rows]) / 1000
        self.kin = np.array([float(r["internal_Km_uM"]) for r in rows]) / 1000
        self.internal = np.array([INDEX[k] for k in names])
        self.external = np.array([EXT.get(k, 0) for k in names])
        self.glutamine = names.index("Q")
        self.imported = np.array([names.index(pair[0]) for pair in ASCT])
        self.exported = np.array([names.index(pair[1]) for pair in ASCT])
        self.columns = np.array([J["ASCT_" + pair] for pair in ASCT])
        # The two annotated directions may have distinct IDs. The amino
        # acid received by the cell must leave the corresponding medium.
        signs = np.eye(len(INDEX))
        wanted = signs[self.internal[self.imported]] - signs[self.internal[self.exported]]
        if not (
            np.array_equal(wanted, network.aa[:, self.columns].T)
            and np.array_equal(wanted[:, Q], network.q_in[self.columns])
        ):
            raise ValueError("Invalid Human-GEM ASCT2 pair directions")
        for k in names:
            if k != "Q" and not np.array_equal(
                wanted[:, INDEX[k]], network.external[EXT[k], self.columns]
            ):
                raise ValueError(f"Invalid extracellular ASCT2 exchange for {k}")

    def rates(self, d, free, capacity):
        outside = d.medium_mm[self.external]
        outside[self.glutamine] = d.gln_mm
        inside = free[self.internal] / d.whole_pl
        inside[self.glutamine] = free[Q] / d.amino_pl
        face = np.maximum(0.0, outside) / self.kout
        reverse = inside / self.kin
        # One site exposed to several competitors on each side. Independent
        # saturations bound total exchange by capacity. Retain only *net*
        # exchange per pair, so the same traffic is never billed twice.
        i, j = self.imported, self.exported
        difference = face[i] * reverse[j] - face[j] * reverse[i]
        return capacity * np.maximum(0.0, difference) / ((1 + face.sum()) * (1 + reverse.sum()))
