"""Optional postmitotic envelope assembly in a human cell-free scenario.

Reactome R-HSA-9624893, PMID 11231159. Assume a Ran-GTP-bearing
membrane unit fuses into an existing envelope per hydrolysis. Count
membrane equivalents, not vesicle number. PMID 15037602 supports a
pre-existing modified RanGAP1 fraction. Allow an additional fraction
to access shared SUMO1-UBC9 during reassembly as for l10_aurka_sumo.
Compare fusion and competing SUMO transfer with equal membrane pulses
and different supplies of accessible unmodified RanGAP1.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RanEnvelopeFusion(Component):
    source = (
        "Count one SUMO1 per chain of the Reactome homodimer, with "
        "effective concerted activation. Assume 1 T transfer at unit "
        "UBC9, slow 10 T editing before retirement, and one envelope "
        "turnover per T at unit active dimer. RanBP2 permissive, "
        "other fusion machinery and water buffered."
    )
    precursor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ubc9: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    vesicles: Stock = reads_amount(U)
    envelope: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    modification = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(0.1 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=modification * precursor * donor * donor,
                     per_cycle=[move(1, precursor, gap), move(2, donor, ubc9)])
    edit = cycle(rate=editing * gap, per_cycle=[move(1, gap, precursor), form(2, sumo)])
    fuse = cycle(rate=hydrolysis * gap * vesicles,
                 per_cycle=[move(1, vesicles, envelope), form(1, ran), form(1, pi)],
                 publish_extent=True)


# Cytosol indexes the exposed face of the reforming envelope.
precursor = cell.stock(cytosol, "rangap1_dimer", U)
gap = cell.stock(cytosol, "ne_sumo1_rangap1_dimer", U)
vesicles = cell.stock(cytosol, "ne_vesicles_ran_gtp", U)
envelope = cell.stock(cytosol, "fused_ne_membrane", U)
ran = cell.stock(cytosol, "ran_gdp", U)
route = RanEnvelopeFusion(precursor=precursor, gap=gap, donor=charged, ubc9=free,
                          sumo=released, vesicles=vesicles, envelope=envelope, ran=ran, pi=phosphate_c)
supply = synthesis(precursor, 0 * U / T, source="No new dimers in the default pulse.")
loss = degradation(precursor, 0.05 / T, source="Assume 20 T mean unmodified lifetime.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route, supply, loss,
    SharedDraw(pool=precursor).named("cytosol_rangap1_dimer_shared_draw"))
# Count two SUMOs per active dimer and one Ran per unfused membrane unit.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, gap, vesicles, envelope, ran)}
