"""Compare GART access at equal PRPP and glutamine across active
PPAT amounts. NAMPT and salvage lose PRPP while GART gains its
amine. Count one amide nitrogen transferred per pentose, retaining
one phosphate on the sugar and two in PPi. Assume rapid GART capture
in this interval and omit spontaneous phosphoribosylamine loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_shmt1 import amine
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineEntry(Component):
    source = (
        "Q06203 RHEA:14905 reverse of displayed equation. Buffer "
        "water and Mg. PMID 13654403 motivates purine feedback. Match "
        "dilute GART unit-stock rate. The feedback is no longer a "
        "factor on this rate: PMID 4726295 places it on the tetramer "
        "equilibrium, written in l06b_ppat_tetramer, and this stock is "
        "the active small form. Counting it in both places would apply "
        "the same inhibition twice. AMP and GMP stay bound here for "
        "reporting only and are read, not spent."
    )
    enzyme: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    commit = cycle(
        rate=activity * enzyme * activated * donor,
        per_cycle=[move(1, activated, product), move(1, donor, acid), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_prpp_amidotransferase", U)
route = PurineEntry(enzyme=active, activated=prpp, donor=glutamine, product=amine,
                    acid=glutamate, ppi=ppi, amp=amp, gmp=gmp)
parts: tuple[Component, ...] = (
    route,
    # Tetramer association in l06b_ppat_tetramer now draws this pool two at
    # a time beside retirement, so the owner publishes the ceiling. The
    # reaction above reads the enzyme without consuming it.
    Access(pool=active).named("l10_ppat_active_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced supply of mature PPAT at 1 U."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime relative to GART capture."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
