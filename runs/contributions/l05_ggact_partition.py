"""Human-GEM MAR20072 assigns nuclear activity. Treat as conditional
on soluble partition, with no independent enzyme supply. PMID 20110353
supports human GGACT chemistry, not transport. Assume small solutes
exchange at 1/T, enzyme at 0.1/T and nuclear volume 1/5 of cytosol.
Free isodipeptide after proteolysis only. Collapse rapid product exit
into OPLAH and lysine carrier pools. Loss acts on returning enzyme."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l09_ggact import CrosslinkRecovery, enzyme, link, lys_c, cyclic
from runs.contributions.l09_turnover import Access


class CrosslinkPartition(Component):
    source = __doc__
    resident: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    redistribution = parameter(0.1 / T, nonnegative=True)
    diffusion = parameter(1 / T, nonnegative=True)
    enter = cycle(rate=0.2 * redistribution * soluble,
                  per_cycle=[move(1, soluble, resident)], publish_extent=True)
    leave = cycle(rate=redistribution * resident,
                  per_cycle=[move(1, resident, soluble)], publish_extent=True)
    influx = cycle(rate=0.2 * diffusion * peptide,
                   per_cycle=[move(1, peptide, nuclear)], publish_extent=True)
    efflux = cycle(rate=diffusion * nuclear,
                   per_cycle=[move(1, nuclear, peptide)], publish_extent=True)


resident = cell.stock(nucleus, "nuclear_ggact", U)
nuclear = cell.stock(nucleus, "nuclear_glutamyl_epsilon_lysine", U)
reaction = CrosslinkPartition(
    resident=resident,
    nuclear=nuclear,
    soluble=enzyme,
    peptide=link,
)
parts: tuple[Component, ...] = (reaction, 
    CrosslinkRecovery(enzyme=resident, link=nuclear, lysine=lys_c, ring=cyclic,
                      cleavage=2.5 / (U * T)).named("nuclear_ggact_recovery"),
    Access(pool=enzyme).named("ggact_exchange_access"),
    Access(pool=link).named("cytosolic_isodipeptide_access"),
    Access(pool=nuclear).named("nuclear_isodipeptide_access"),
)
start: dict[Stock, Quantity] = {
    resident: 0 * U,
    nuclear: 0 * U,
}
