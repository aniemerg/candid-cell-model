"""P05187 GPI-anchored placental alkaline phosphatase.

PMID 4364120, human placental enzyme inorganic pyrophosphate hydrolysis,
and PMC295625, human circulating substrates in pregnancy. Use this
specific diphosphate activity in an optional placental surface pulse.
PPi supplied by ENPP1 yields two extracellular Pi, in addition to the
third phosphate available through CD73 hydrolysis of the paired AMP.
Track two phosphorus equivalents per remaining PPi. No cytosolic Pi
addition until transport. Exclude other alkaline phosphatase substrates.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l08_ankh import ppi
from runs.contributions.l10_lhpp import LhppHydrolysis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlacentalHydrolysis(LhppHydrolysis):
    source = (
        "PMID 4364120. Assume permissive Mg, buffered solvent and "
        "a 1 U PPi midpoint. Borrow CD73 1/T maximum per active surface "
        "site. No absolute placental kinetics inferred."
    )


active = cell.stock(cytosol, "surface_gpi_alpp_sites", U)
parts: tuple[Component, ...] = (
    PlacentalHydrolysis(enzyme=active, substrate=ppi, product=phosphate),
    synthesis(active, 0 * U / T, source="Optional mature placental surface pulse."),
    degradation(active, 0.1 / T, source="Borrow CD73 10 T surface residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
