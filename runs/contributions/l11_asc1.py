"""Na-independent glycine exchange links the LAT2 and GlyT2 cohorts.

At equal outside glycine compare intracellular alanine available for
leucine import and glycine available to GART. Both amino acid totals
are conserved by this step. Use existing access on each side.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l11_lat2 import alanine, outside_ala
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AscExchange(Component):
    source = (
        "Q9NS82 RHEA:74019, PMID 10863037 human Asc-1 with 4F2hc. "
        "Select exchange mode only. Assume 20 micromolar per U as for "
        "GlyT2 and equal reference volumes. L-alanine Km 9.16 micromolar "
        "gives 0.458 U. Assume 1 U glycine scale without transferring "
        "D-serine affinity. Assume symmetric competition per face and "
        "1/T limiting turnover per heterodimer as for GlyT2."
    )
    carrier: Stock = reads_amount(U)
    gly_i: Stock = reads_amount(U)
    gly_o: Stock = reads_amount(U)
    ala_i: Stock = reads_amount(U)
    ala_o: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.458 * U, within=(0.001, 1000))
    _gi = gly_i / (1 * U)
    _go = gly_o / (1 * U)
    _ai = ala_i / half
    _ao = ala_o / half
    _scale = turnover * carrier / ((1 + _ai + _gi) * (1 + _ao + _go))
    inward = cycle(rate=_scale * _go * _ai,
                   per_cycle=[move(1, gly_o, gly_i), move(1, ala_i, ala_o)], publish_extent=True)
    outward = cycle(rate=_scale * _gi * _ao,
                    per_cycle=[move(1, gly_i, gly_o), move(1, ala_o, ala_i)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc7a10_4f2hc", U)
route = AscExchange(carrier=carrier, gly_i=glycine, gly_o=outside, ala_i=alanine, ala_o=outside_ala)
supply = synthesis(carrier, 0 * U / T, source="Optional preassembled surface heterodimers.")
loss = degradation(carrier, 0.1 / T, source="Borrow GlyT2 10 T surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
