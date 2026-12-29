"""P55087 RHEA:29667. Optional astrocyte surface AQP4.
PMID 32413299 and PMC8825993 support calcium/calmodulin and PKA
dependence of redistribution in human cells. Use Ser276 marking
and permissive calmodulin loading as a combined delivery gate. Start
from an existing intracellular cohort, ignoring isoform differences.

At matched osmole imbalance and PKA compare LRRC8A:D availability
with different calcium pulses. Count tetramers in pore equivalents
in both states with one phosphate per exposed protomer. Assume stable
protein and conserved total water over this short interval.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l12_aqp8 as water
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlialWaterTraffic(Component):
    source = (
        "Assume rapid CaM occupancy with buffered CaM, negligible "
        "calcium depletion and 0.5 U midpoint as in PMCA4. Match "
        "AQP2 per-mark rate and 2 T mean residence. Pool retrieval "
        "and rapid phosphatase reset. Buffer water, Mg and protons."
    )
    reserve: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    delivery = parameter(1 / (U * U * T), nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    _signal = ca / (ca + 0.5 * U)
    insert = cycle(rate=delivery * kinase * reserve * donor * _signal,
                   per_cycle=[move(1, reserve, pores), move(1, donor, spent)], publish_extent=True)
    retrieve = cycle(rate=retrieval * pores, per_cycle=[move(1, pores, reserve), form(1, pi)],
                     publish_extent=True)


reserve = cell.stock(cytosol, "internal_aqp4_pores", U)
pores = cell.stock(cytosol, "surface_aqp4_ps276", U)
delivery = GlialWaterTraffic(reserve=reserve, pores=pores, kinase=pka, ca=calcium,
                             donor=atp_c, spent=adp_c, pi=phosphate_c)
# Match AQP8 per-pore mobility with common water access from l08_aqp1.
exchange = water.WaterExchange(
    channels=pores, na_i=water.sodium_in, na_o=water.sodium_out,
    k_i=water.potassium_in, k_o=water.potassium_out, cl_i=water.chloride_in,
    cl_o=water.chloride_out, inside=water.inside, outside=water.outside,
).named("glial_aqp4_water")
parts: tuple[Component, ...] = (delivery, exchange)
start: dict[Stock, Quantity] = {reserve: 0 * U, pores: 0 * U}
