"""Q6ZNW5 RHEA:30387. GDP-D-glucose phosphorolysis in the cytosol.

PMID 21507950 supports human GDPGP1 activity and proposes off-substrate
GDP-D-mannose pyrophosphorylase as a source. Keep the GMPPB side
flux provisional. The two steps recycle G1P at net cost of GTP and
Pi, producing GDP and PPi. G1P re-enters PGM1 and GDP is available
to nucleotide exchange. Count GDP-glucose with both sugar and guanine.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mpi import activator
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GdpGlucoseRecovery(Component):
    source = (
        "PMID 21507950 apparent GDP-D-glucose Km 2 µM at 31 °C, "
        "0.02 U at 100 µM/U. Assume Pi midpoint 1 U and 1/T maximum. "
        "Use 1% of the low-load GDP-Man coefficient at equal sugar "
        "supply for a small illustrative side flux, with Mg buffered."
    )
    synthase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    g1: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    side = parameter(0.01 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    produce = cycle(
        rate=side * synthase * g1 * gtp,
        per_cycle=[move(1, g1, sugar), spend(1, gtp), form(1, ppi)],
        publish_extent=True,
    )
    salvage = cycle(
        rate=turnover * enzyme * sugar / (0.02 * U + sugar) * pi / (1 * U + pi),
        per_cycle=[move(1, sugar, g1), spend(1, pi), form(1, gdp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gdpgp1", U)
sugar = cell.stock(cytosol, "gdp_glucose", U)
route = GdpGlucoseRecovery(
    synthase=activator, enzyme=active, g1=g1p, gtp=gtp, gdp=gdp, sugar=sugar, pi=phosphate_c, ppi=ppi,
)
# GDPGP1 (UniProt Q6ZNW5, RHEA:30387) supplies the cytosol pool read by GdpGlucoseRecovery.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "GDPGP1", active, 0.05 * U / T,
    source='Assume balanced 1 U supply as for GMPPB.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow GMPPB active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, sugar: 0 * U}
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l10_gdpgp1_active_access"),
)
