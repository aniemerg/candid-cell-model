"""Q92558. PMID 10970852 reports competition at overlapping actin
and PKA contacts on WAVE1. PMID 25097019 supports PRKAR2A binding.
Restrict access to the open RAC3-engaged WRC, selecting one RII-alpha
dimer per WAVE1. Explicitly follow a supplemental regulatory-subunit
pulse, separate from implicit PKA regulation. No kinase transfer.

At fixed RAC3 and WRC vary RII and compare Arp2/3 recruitment.
Approximate rapid actin competition without measurable depletion
of the monomer pool. Assume RII occupancy precludes productive
branching and must end before RAC3 leaves. Count held once in WRC,
RII, RAC3 and bound GTP balances. No new WAVE synthesis here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rac3 import engaged
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class KinaseAnchoring(Component):
    source = __doc__
    complexed: Stock = reads_amount(U)
    rii: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    # Assume half accessibility at 1 U ACTB. Borrow RAC3 unit
    # encounter, 2 T residence and 2/T combined access limit.
    limit = parameter(2 / T, nonnegative=True)
    access = share(complexed, capacity=limit * complexed, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    competition = parameter(1 / U, nonnegative=True)
    capture = cycle(rate=bind * complexed * rii / (1 + competition * monomer),
                    per_cycle=[move(1, complexed, held), spend(1, rii)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, complexed), form(1, rii)])


rii = cell.stock(cytosol, "available_prkar2a_dimer", U)
held = cell.stock(cytosol, "rac3_gtp_wave1_prkar2a", U)
parts: tuple[Component, ...] = (
    # Six components now claim this dimer pool: WAVE1 anchoring here,
    # ciliary transit (l01_akap14), WAVE2 (l01_wasf2), AKAIN1 (l06_akain1),
    # CRYBG3 (l06_crybg3) and the RSPH3 anchor (l12b_rsph3_prkar2a). It had
    # no allocation policy, so concurrent draws could exceed it. Add the one
    # policy here, in the owner's file, at the usual two uses per T.
    Access(pool=rii).named("available_prkar2a_dimer_access"),
    KinaseAnchoring(complexed=engaged, rii=rii, monomer=actb_protein, held=held),
)
start: dict[Stock, Quantity] = {rii: 0 * U, held: 0 * U}
