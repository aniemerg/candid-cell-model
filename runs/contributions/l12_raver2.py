"""Q9HCJ3 nuclear RAVER2. PMID 19962980: full-length Raver2 failed
to bind RNA directly in vitro, so recruit through PTB only. PMID 16982681:
PTB interferes with U2AF65 at beta-tropomyosin exon 6B. Borrow competition
for an optional model tract, without assigning a RAVER2 target gene.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_u2af import free_u2af
from runs.nuclear_inventory import cell, nucleus


class TractCompetition(Component):
    source = (
        "Hypothesize obligatory RAVER2 release before PTB dissociation. "
        "Use one equivalent per partner. Match l04_u2af recognition, "
        "allow two engagements per available U per T and assume 1 T "
        "residence at each stage. Hold transcript sites intact."
    )
    sites: Stock = reads_amount(U)
    ptb: Stock = reads_amount(U)
    raver: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=limit * sites, grant=proportional)
    split = share(blocked, capacity=limit * blocked, grant=proportional)
    block = cycle(rate=capture * ptb * sites, per_cycle=[move(1, sites, blocked), spend(1, ptb)])
    clear = cycle(rate=release * blocked, per_cycle=[move(1, blocked, sites), form(1, ptb)])
    recruit = cycle(rate=capture * raver * blocked,
                    per_cycle=[move(1, blocked, retained), spend(1, raver)])
    leave = cycle(rate=release * retained, per_cycle=[move(1, retained, blocked), form(1, raver)])
    accept = cycle(rate=capture * factor * sites,
                   per_cycle=[move(1, sites, recognized), spend(1, factor)])
    recycle = cycle(rate=release * recognized,
                    per_cycle=[move(1, recognized, sites), form(1, factor)])


sites, ptb, raver, blocked, retained, recognized = (
    cell.stock(nucleus, s, U) for s in ("ptb_tract", "ptbp1", "raver2", "tract_ptb",
                                       "tract_ptb_raver2", "tract_u2af")
)
competition = TractCompetition(sites=sites, ptb=ptb, raver=raver, factor=free_u2af,
                               blocked=blocked, retained=retained, recognized=recognized)
parts: tuple[Component, ...] = (competition,)
# Add a tract pulse. Include recognized in the pre-existing U2AF balance.
start: dict[Stock, Quantity] = {
    sites: 0 * U, ptb: 1 * U, raver: 1 * U, blocked: 0 * U, retained: 0 * U, recognized: 0 * U,
}
