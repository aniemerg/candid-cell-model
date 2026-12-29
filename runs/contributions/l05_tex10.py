"""Q9NXF1 GO:0120330 and GO:0000448. Human cell fractionation
(PMC3279398 Fig 5) places TEX10, WDR18 and PELP1 with 32S pre-rRNA.
Model TEX10 as an assembly partner, with nuclease activity from the
LAS1L-containing set. Assume one set per TEX10. Separate the cleavage
step from entry into the joint eL31/uL15 particle. Timing of protein
incorporation is a bookkeeping boundary. Spacers are implicit.

Introduce TEX10 explicitly. At 1 U each, assume 1 T assembly, 2 T
complex residence and 1 T processing. Keep one large-subunit coding
set across cleavage and borrow the joint assembly rate. Its existing
direct route still competes for uncleaved sets. Compare cleavage extent
to total depletion of the shared precursor in a closed precursor pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import flow
from runs.contributions import l05_processome as ss, l05_rpl31, l06_rpl27a, l06_gtpbp4
from runs.contributions.l09_turnover import Access


class RixosomeAssembly(Component):
    source = __doc__
    tex10: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=association * tex10 * partners,
        per_cycle=[spend(1, tex10), spend(1, partners), form(1, active)],
    )
    separate = cycle(
        rate=off_rate * active,
        per_cycle=[spend(1, active), form(1, tex10), form(1, partners)],
    )
    cut = flow(source=precursor, target=processed, rate=cleavage * active * precursor,
               publish_total=True)
    mature = cycle(
        rate=maturation * processed * el31 * ul15,
        per_cycle=[spend(1, processed), spend(1, el31), spend(1, ul15), form(1, particle)],
        publish_extent=True,
    )


tex10 = cell.stock(nucleus, "available_tex10", U)
partners = cell.stock(nucleus, "rixosome_partner_sets", U)
active = cell.stock(nucleus, "assembled_rixosome", U)
processed = cell.stock(nucleus, "its2_cleaved_rrna_sets", U)
reaction = RixosomeAssembly(
    tex10=tex10,
    partners=partners,
    active=active,
    processed=processed,
    precursor=ss.remainder,
    el31=l05_rpl31.imported,
    ul15=l06_rpl27a.nuclear,
    particle=l06_gtpbp4.particle,
)
# Separation and l02_mdn1 marking both draw on assembled sets.
parts: tuple[Component, ...] = (reaction, Access(pool=active).named("assembled_rixosome_access"))
start: dict[Stock, Quantity] = {
    tex10: 0 * U,
    partners: 1 * U,
    active: 0 * U,
    processed: 0 * U,
}
