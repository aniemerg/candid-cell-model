"""R-HSA-400492 and PMID 16476726 support PC1/3-dependent
intestinal proGIP maturation. Use the intestinal K-cell GIP(1-42)
branch only. Borrow the shared trans-Golgi PCSK1 pool as a proxy
for enzyme entering immature granules. Pool flanking cleavages and
terminal trimming with permissive water and exopeptidases. Count
one set of discarded residues per mature hormone.

Compare intact GIP delivery and subsequent DPP4 turnover across
PCSK1 supplies with no external ligand pulse. Follow GIPR only as
a separate receiver at this shared extracellular boundary. Count
one hormone equivalent per chain throughout export, maturation,
release and either receptor occupancy or truncation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_trh import pc1, sorting
from runs.contributions.l05_gip import ligand
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProGipProcessing(Component):
    source = "Borrow PCSK1 saturation from TRH and the 2 T granule residence from PYY."
    precursor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    secretion = parameter(0.5 / T, nonnegative=True)
    cleavage = cycle(rate=sorting.turnover * enzyme * precursor / (sorting.half + precursor),
                     per_cycle=[move(1, precursor, mature), form(1, residual)], publish_extent=True)
    release = flow(source=mature, target=outside, rate=secretion * mature, publish_total=True)


# ER through granule indexing follows l02_pyy.
er, loaded, outbound, golgi, mature, residual = (cell.stock(cytosol, name, U) for name in (
    "progip_er", "progip_copii", "progip_outbound", "progip_golgi", "gip_granule", "progip_flank_sets",
))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("progip_export"),
    ProGipProcessing(precursor=golgi, enzyme=pc1, mature=mature, residual=residual, outside=ligand),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi, mature, residual)}
