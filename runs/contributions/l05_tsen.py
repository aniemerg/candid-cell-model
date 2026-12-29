"""R-HSA-5696813, human TSEN reconstitution (PMC7641302) and
human Tyr precursors (doi:10.1016/j.febslet.2014.09.001).
Assume 2% of CCA-ended transcripts carry the Tyr intron and are
otherwise mature. Assign identity before export, so the same RNA
cannot also enter generic XPOT. RTCB owns Tyr ligation and export.
Model both cuts as one event yielding a matched cyclic-phosphate and
hydroxyl exon pair plus one linear intron. Use a 1 T sorting delay
and unit-enzyme 1/T cleavage as for nuclear leader removal."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, share, proportional
from runs.contributions.l05_elac2 import extended
from runs.contributions.l07_rtcb import pairs


class NuclearSplicing(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    fraction = parameter(0.02, within=(0, 1))
    sorting = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    access = share(extended, capacity=sorting * extended, grant=proportional)
    select = flow(source=extended, target=tyr, rate=sorting * fraction * extended)
    pass_through = flow(source=extended, target=eligible, rate=sorting * (1 - fraction) * extended)
    excise = cycle(rate=cleavage * active * tyr,
                   per_cycle=[spend(1, tyr), form(1, pairs), form(1, intron)],
                   publish_extent=True)


active = cell.stock(nucleus, "active_tsen", U)
eligible = cell.stock(nucleus, "xpot_eligible_trna", U)
tyr = cell.stock(nucleus, "tyr_trna_intron_bearing", U)
intron = cell.stock(nucleus, "tyr_trna_intron", U)
reaction = NuclearSplicing(
    active=active,
    eligible=eligible,
    tyr=tyr,
    intron=intron,
    extended=extended,
    pairs=pairs,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    eligible: 0 * U,
    tyr: 0 * U,
    intron: 0 * U,
}
