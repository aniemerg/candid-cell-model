"""Q9ULD4 GO:0036408 and human cell experiments (PMID 26620551)
support H3K14 acetylation by BRPF3-HBO1. Represent BRPF3 as the
specificity partner of an assembled active HBO1 complex. Exclude
HBO1 already in the JADE complexes. No origin-specific site counts
are inferred. Share both the nuclear donor and the four H3K14 sites
with CPX-989. Borrow its synthetic K14 coefficient for an equal-input
comparison. Assume at most two writes per available site per T across
all consumers. Each mark returns one CoA and retains the complex."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l05_pcaf989 import h3, h3ac
from runs.contributions.l07_saga import acetyl_coa, coa


class Brpf3Writing(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    h3: Stock = reads_amount(U)
    h3ac: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.125 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(h3, capacity=limit * h3, grant=proportional)
    acetylate = cycle(
        rate=activity * active * h3 * donor,
        per_cycle=[spend(1, h3), spend(1, donor), form(1, h3ac), form(1, coa)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_brpf3_hbo1", U)
reaction = Brpf3Writing(
    active=active,
    h3=h3,
    h3ac=h3ac,
    donor=acetyl_coa,
    coa=coa,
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
