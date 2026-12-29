"""Deliver finite extracellular thiamine to the existing TPK1 route.

Use l06_tpk1's apo PDC and UTP comparison, relocating its 1 U thiamine
pulse outside. Compare equal pulses at 0 and 1 U initial active carrier.
Outside depletion equals cumulative entry. Entry minus TPK1 use remains
free inside for an initially empty cytosol. Replacement can restore
delivery after an initial delay even for the empty carrier start.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l06_tpk1 import thiamine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThiamineUptake(Component):
    source = (
        "O60779 GO:0015234 IDA PMID 21836059 supports carrier uptake. "
        "UniProtKB SLC19A2 human reports apparent Km 2.83 micromolar at "
        "pH 7.4. Borrow saturation only. In a fixed exterior volume define "
        "one external pulse unit as half-saturating. No measured volume "
        "or absolute uptake scale. Assume one transfer per carrier per T "
        "at saturation and a short inward pulse with negligible efflux."
    )
    surface: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    entry = flow(
        source=external, target=internal,
        rate=capacity * surface * external / (half + external),
        publish_total=True,
    )


# Boundary amounts follow the glucose_outside convention of l08_trarg1.
thiamine_out = cell.stock(cytosol, "thiamine_outside", U)
thtr1 = cell.stock(cytosol, "surface_slc19a2", U)
start: dict[Stock, Quantity] = {thiamine_out: 0 * U, thtr1: 1 * U}
uptake = ThiamineUptake(surface=thtr1, external=thiamine_out, internal=thiamine)
parts: tuple[Component, ...] = (
    uptake,
    pt.synthesis(thtr1, 0.1 * U / T, source="Assume steady surface delivery at reference abundance."),
    pt.degradation(thtr1, 0.1 / T, source="Assume a 10 T mean active surface lifetime."),
)
