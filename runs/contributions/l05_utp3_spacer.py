"""Q9NQZ2 human SSU PMID 34516797, human UTP3-dependent
A0 processing PMC11381329. Resolve an optional A0 interval after
the pooled early cuts of l04_utpa, before pre-A1. Reuse nuclear
UTP3 delivered alongside MPP10. Interpret upstream material in
l04_utpa as pre-A0 fragments and l04_zcchc7 spacer as the residual
A1 piece for this subset. Count one additional A0 fragment per exit.

Assume an assisted route into the NGDN-containing pathway alongside
lumped maturation. UTP3 recruits permissive machinery and returns,
without assigning it nuclease activity. Vary KPNA3 delivery at
fixed NGDN and follow post-A1 release. One 18S and one large RNA
region per particle, one UTP3 per occupied state. Use 1 T capture
at unit factor and a 1 T delay as for UTP-A processing.

Q9Y324 FCF1/UTP24, PMIDs 26237581, 27034467 and 34516797.
Human site 1 requires the PIN nuclease. Separate A0 release from
the requirement for active UTP24 at A1. Resolve loading before
NGDN departure without assigning an exact arrival stage in vivo.
Borrow RRP36-scale association, 1 T at 0.25 U free enzyme.
Track UTP24 through NGDN states, the existing A1 cut and subsequent
processome reuse. Vary UTP24 and compare A0 and A1 fragments."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l05_utp3 import retained
from runs.contributions.l04_utpa import processed
from runs.contributions.l05_ngdn import pending
from runs.contributions.l09_turnover import Access


class Utp3Spacer(Component):
    source = __doc__
    occupied: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=association * processed * factor,
                   per_cycle=[move(1, processed, occupied), spend(1, factor)])
    excise = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, waiting), form(1, factor), form(1, fragment)],
                   publish_extent=True)


    loading = parameter(4 / (U * T), nonnegative=True)
    license = cycle(rate=loading * nuclease * waiting,
                    per_cycle=[move(1, waiting, pending), spend(1, nuclease)], publish_extent=True)


nuclease = cell.stock(nucleus, "free_nucleolar_fcf1", U)
waiting = cell.stock(nucleus, "post_a0_waiting_fcf1", U)
occupied = cell.stock(nucleus, "utp3_engaged_before_a0", U)
fragment = cell.stock(nucleus, "utp3_a0_fragment", U)
reaction = Utp3Spacer(
    occupied=occupied, nuclease=nuclease, waiting=waiting,
    fragment=fragment,
    factor=retained,
    processed=processed,
    pending=pending,
)
parts: tuple[Component, ...] = (reaction,
    Access(pool=nuclease).named("fcf1_access"),
    synthesis(nuclease, 0.025 * U / T, source="Assume free input as for RRP1."),
    degradation(nuclease, 0.1 / T, source="Borrow RRP1 free 10 T lifetime."),
    Access(pool=processed).named("utp3_a0_access"),)
start: dict[Stock, Quantity] = {
    occupied: 0 * U, nuclease: 0.25 * U, waiting: 0 * U,
    fragment: 0 * U,
}


# FCF1 (UniProt Q9Y324, GO:0032040) supplies the nucleus pool read by Utp3Spacer.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "FCF1", nuclease, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
