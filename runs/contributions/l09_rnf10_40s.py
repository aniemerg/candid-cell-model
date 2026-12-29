"""A marked 40S subunit is destroyed unless USP10 gets to it first.

Q8N5U6, PMID 34348161 (Garshott et al. 2021, Cell Rep, human cells with
PAR-CLIP): raising RNF10 increases 40S ribosomal subunit degradation as the
loss of USP10 does, RNF10 monoubiquitinates RPS2 and RPS3, part of that
through ZNF598-dependent sensing of collided ribosomes and part from
impaired initiation and elongation, and the impeded ribosomes are tagged at
their 40S subunit for subsequent programmed degradation unless rescued by
USP10. The GO rows give protein monoubiquitination and cytosolic ribosome
from that study.

l09_rnf10 marks RPS3 on half-mer 40S subunits and has the G3BP1-USP10 pair
strip the mark, which returns the particle to the mature pool of
l05_processome. The other fate was missing, so the mark could only ever be
undone. Add the programmed loss: a marked subunit is committed through the
shared proteasome capacity of l09_turnover and counted as a spent particle.

So the marked pool now has two competing fates, USP10 availability decides
how many subunits come back to initiation, and the proteasome gains a client
that the ERAD, RQC and GID routes also queue for. The half-mer cohort is
optional and starts at zero, so the default cell is unchanged.

Compare recovered 40S and free proteasome slots across USP10 inputs at a
matched half-mer pulse. One unit stands for a whole small subunit, so its
proteins and 18S rRNA are not itemized and the ubiquitin travels with it;
the paper shows the degradation, not the machinery, so this route is the
cell's general one. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_rnf10 import marked
from runs.contributions.l09_turnover import Access, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SubunitDisposal(Component):
    source = (
        "PMID 34348161 for the fate and its competition with USP10. No rate "
        "is reported. Borrow the l09_erad 0.5/(U T) proteasome encounter, "
        "half the 1/(U T) rescue coefficient of l09_rnf10 at unit partners, "
        "so a rescue enzyme at unit amount usually wins. Assume the whole "
        "particle is disassembled in one lumped step at the l09_turnover "
        "0.75/T completion rate, which leaves the unfolding and the fate of "
        "the 18S rRNA unresolved."
    )
    capacity: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    spent_particles: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    digest = cycle(rate=completion * occupied,
                   per_cycle=[spend(1, occupied), form(1, capacity), form(1, spent_particles)],
                   publish_extent=True)


occupied, spent_particles = (
    cell.stock(cytosol, name, U)
    for name in ("proteasome_marked_40s", "spent_40s_particle_equivalents")
)
# The marked subunits, the proteasome capacity and the rescue enzymes keep
# their declarations, starting amounts and policies with their owners.
disposal = SubunitDisposal(capacity=free, occupied=occupied,
                           spent_particles=spent_particles).named("l09_marked_40s_disposal")
parts: tuple[Component, ...] = (
    Delivery(extracted=marked, available=free, occupied=occupied).named("l09_deliver_marked_40s"),
    disposal,
    Access(pool=occupied).named("l09_proteasome_marked_40s_access"),
)
# Each occupied unit counts one small subunit with its ubiquitin and one
# proteasome slot until the particle is spent.
start: dict[Stock, Quantity] = {occupied: 0 * U, spent_particles: 0 * U}
