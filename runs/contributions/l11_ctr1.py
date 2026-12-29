"""Finite extracellular Cu(I) supply to the shared ATOX1 donor pool.

Supply reduced copper to a fixed extracellular reference volume. Follow
ATP7B delivery and downstream copper loading. Add outside to the ATOX1
copper balance. One carrier U counts trimers, not subunits.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_atox import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CopperEntry(Component):
    source = (
        "O15431, PMID 11734551 saturable energy-independent radiocopper "
        "uptake in mammalian cells, PMID 23658018 surface hCTR1 trimer. "
        "UniProt apparent Km 1.71 micromolar, alternate 8.9 micromolar "
        "(PMID 16135512). Assume 1 U outside corresponds to 1 micromolar "
        "in this bath only. Use the first assay scale without averaging. "
        "Assume buffered intracellular capture suppresses reverse flux "
        "and fixed pH over short uptake. Synthetic 1/T maximal turnover "
        "chosen to match ATP7B demand at half-saturation and unit pools. "
        "No conversion from seconds to model time."
    )
    trimers: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    buffered: Stock = reads_amount(U)
    half = parameter(1.71 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = flow(source=outside, target=buffered,
                  rate=turnover * trimers * outside / (half + outside), publish_total=True)


trimers = cell.stock(cytosol, "surface_ctr1_trimers", U)
outside = cell.stock(cytosol, "extracellular_cu_i", U)
entry = CopperEntry(trimers=trimers, outside=outside, buffered=donor)
supply = synthesis(trimers, 0.1 * U / T, source="Effective surface assembly balancing loss at 1 U.")
loss = degradation(trimers, 0.1 / T, source="Borrow ATP7B 10 T lifetime at low copper.")
parts: tuple[Component, ...] = (entry, supply, loss)
start: dict[Stock, Quantity] = {trimers: 1 * U, outside: 0 * U}
