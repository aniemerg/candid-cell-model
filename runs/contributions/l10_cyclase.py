"""Track an incremental GTP supply alongside the buffered basal eIF2 route.

CPX-928 Description, NO-responsive human alpha1/beta1 cyclase. PMID 10995472
recombinant human heterodimer in Sf9 cells showed pyrophosphate inhibition.
Borrow the direction only, treating heme and NO occupancy as part of active
abundance. Assume half inhibition at 1 U pyrophosphate. CPX-2716 and CPX-429
as in l05_exchange motivate one extra eIF2 GDP exchange per GTP consumed.
GDP counts displaced molecules. A ready factor carries the incoming nucleotide
until implicit hydrolysis on recovery. Basal exchange uses an untracked pool.
Rag and Rab bound nucleotides are not free substrate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.l05_dtd1 import ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.nucleotide_pools import gtp
from runs.protein_turnover import degradation, synthesis


class GTPPartition(Component):
    source = (
        "Synthetic turnover of 0.5 per T at unit cyclase, first order in donor. "
        "At 1 U each donor and exchange capacity the incremental eIF2 route "
        "matches basal recycling. Proportional mobilization ceilings in 1/T."
    )
    cyclase: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    reload_rate = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    donors = share(donor, capacity=limit * donor, grant=proportional)
    factors = share(waiting, capacity=limit * waiting, grant=proportional)
    # The displaced GDP this module declares is spent by many components as
    # well, among them the elongation factor reloads (l06_eef1b, l05_eefsec,
    # l07_eef1akmt2), the RHOT2 rebind (l03_rhot2_gtp), pyruvate kinase
    # (l10_pkm) and the NME4 GDP arm (l10_nme4_gdp). It had no allocation
    # policy; give it the one it needs here, where it is declared, on the same
    # proportional ceiling as the donor above.
    returned = share(displaced, capacity=limit * displaced, grant=proportional)
    cyclize = cycle(
        rate=activity * cyclase * donor / (1 + inhibition * ppi),
        per_cycle=[spend(1, donor), form(1, cyclic), form(1, ppi)],
        publish_extent=True,
    )
    reload = cycle(
        rate=reload_rate * exchange * waiting * donor,
        per_cycle=[spend(1, waiting), spend(1, donor), form(1, loaded), form(1, displaced)],
        publish_extent=True,
    )


gdp = cell.stock(cytosol, "gdp", U)
cgmp = cell.stock(cytosol, "cgmp", U)
sgc = cell.stock(cytosol, "active_sgc_a1b1", U)
eif2b = cell.stock(cytosol, "supplemental_eif2b", U)
partition = GTPPartition(cyclase=sgc, exchange=eif2b, donor=gtp, displaced=gdp,
                         cyclic=cgmp, ppi=ppi, waiting=spent, loaded=ready)
parts: tuple[Component, ...] = (
    partition,
    *(part for enzyme in (sgc, eif2b) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume sustained assembly balancing initial loss."),
        degradation(enzyme, 0.1 / T, source="Illustrative mean lifetime 10 T."),
    )),
)
# Defined free nucleotide pulse with no accumulated products.
start: dict[Stock, Quantity] = {
    gtp: 1 * U, gdp: 0 * U, cgmp: 0 * U, sgc: 1 * U, eif2b: 1 * U,
}
