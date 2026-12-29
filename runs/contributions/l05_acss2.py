"""Q9NR19 GO:0003987. Bulusu et al. (PMID 28099844) found nuclear
acetate recycling in oxygen- and serum-limited tumor cells. Represent
that state with 1 U active nuclear ACSS2 and rapid nucleotide exchange
with cytosol. Assume 1 U/T ligation at unit inputs in a dilute regime,
folding intermediates into one cycle. CoA and acetate must actually be
released or supplied. Track one acetyl group and one CoA per ligation."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l07_sin3b import acetate
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l05_dtd1 import amp, ppi


class NuclearRecapture(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    ligate = cycle(
        rate=activity * active * acetate * coa * atp,
        per_cycle=[spend(1, acetate), spend(1, coa), spend(1, atp),
                   form(1, product), form(1, amp), form(1, ppi)], publish_extent=True,
    )


active = cell.stock(nucleus, "nuclear_active_acss2", U)
reaction = NuclearRecapture(
    active=active,
    acetate=acetate,
    coa=coa,
    atp=atp_c,
    product=acetyl_coa,
    amp=amp,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
}
