"""Q5VTE6 row 476642 and PMID 32732418 support human ANGEL2
removal of terminal cyclic phosphate. Mammalian cell-free work
(PMID 31011209) places loss of the complete CCA end before repair
by TRNT1. Supply a defined tyrosine tRNA fragment cohort rather than
assign every modeled stall to this isoacceptor. Return repaired tRNA
to the same pool used by YARS1. Buffer magnesium and water.

Count the cyclic phosphate as released Pi. Pool three additions with
one limiting CTP encounter, but consume two CTP plus one ATP. The new
CCA residues remain on tRNA. Assume 1 T for end cleaning and 2 T for
the pooled additions at unit amounts, before nucleotide competition."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l05_dtd1 import free, ppi
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_sgpl1 import ctp


class TyrEndRepair(Component):
    source = __doc__
    angel2: Stock = reads_amount(U)
    trnt1: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    hydroxyl: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    cleaning = parameter(1 / (U * T), nonnegative=True)
    extension = parameter(0.5 / (U * U * U * T), nonnegative=True)
    clean = cycle(
        rate=cleaning * angel2 * cyclic,
        per_cycle=[spend(1, cyclic), form(1, hydroxyl), form(1, pi)], publish_extent=True,
    )
    restore = cycle(
        rate=extension * trnt1 * hydroxyl * ctp * atp,
        per_cycle=[spend(1, hydroxyl), spend(2, ctp), spend(1, atp),
                   form(1, repaired), form(3, ppi)], publish_extent=True,
    )


angel2 = cell.stock(cytosol, "active_angel2", U)
trnt1 = cell.stock(cytosol, "active_trnt1", U)
cyclic = cell.stock(cytosol, "trna_tyr_cyclic_no_cca", U)
hydroxyl = cell.stock(cytosol, "trna_tyr_hydroxyl_no_cca", U)
reaction = TyrEndRepair(
    angel2=angel2,
    trnt1=trnt1,
    cyclic=cyclic,
    hydroxyl=hydroxyl,
    pi=phosphate_c,
    ctp=ctp,
    atp=atp_c,
    ppi=ppi,
    repaired=free,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (angel2, trnt1,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    angel2: 1 * U,
    trnt1: 1 * U,
    cyclic: 0 * U,
    hydroxyl: 0 * U,
}
