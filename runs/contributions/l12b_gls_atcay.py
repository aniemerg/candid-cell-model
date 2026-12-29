"""Caytaxin holds kidney-type glutaminase outside the matrix and carries it away.

UPB-O94925-Q86WG3 (UniProtKB 2026_04, O94925 SUBUNIT). PMID 16899818
(Buschdorf 2006; co-immunoprecipitation from brain, direct binding
assays, overexpression in PC12 cells): caytaxin (BNIP-H) binds KGA
directly, moves it from mitochondria to neurite terminals and lowers
steady-state glutamate by inhibiting KGA activity. PMID 19861499
(cultured hippocampal neurons): caytaxin rides kinesin-1 through its
light chains, the transport already in l12_atcay.

Reconcile locations: mature KGA is in the matrix and caytaxin is
cytosolic and axonal. Let them meet before import, on the KGA
precursor that l03_gls now resolves. Whether caytaxin also withdraws
KGA already associated with mitochondria is not settled by the source
and is not modeled.

What another mechanism sees: each held KGA is one fewer matrix site,
so glutamine hydrolysis and the glutamate and ammonium that EARS2,
GLUD1 and the other matrix users share fall with caytaxin supply.
Held caytaxin competes for kinesin-1 like free caytaxin, and the pair
travels as one cargo. Inhibition is measured in direction. Complete
silence of held KGA, in transit and at the distal site, is assumed.
The authors propose local glutamate synthesis control at terminals.
Distal release is left out, so the distal pair is an end state here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l03_gls import precursor
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_atcay import NeuriteTransport, cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlutaminaseHold(Component):
    source = (
        "PMID 16899818, direct binding, stoichiometry not reported. "
        "Assume one KGA chain per caytaxin, capture 1/(U T) and 2 T "
        "residence before motor loading, the scales l12_atcay borrows "
        "for its own encounters. Against 4/T import, 1 U caytaxin "
        "diverts about one new chain in five. That split is a "
        "consequence of assumed rates and not a measured fraction. "
        "Released KGA returns to the precursor pool and can still import."
    )
    enzyme: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(
        rate=capture * enzyme * adaptor,
        per_cycle=[spend(1, enzyme), spend(1, adaptor), form(1, held)],
        publish_extent=True,
    )
    free = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, enzyme), form(1, adaptor)],
    )


held = cell.stock(cytosol, "proximal_caytaxin_kga", U)
riding = cell.stock(cytosol, "klc_kinesin_caytaxin_kga", U)
distal = cell.stock(cytosol, "neurite_distal_caytaxin_kga", U)
parts: tuple[Component, ...] = (
    GlutaminaseHold(enzyme=precursor, adaptor=cargo, held=held).named("l12b_caytaxin_kga_hold"),
    # Release here and motor loading below both draw on the held pair.
    Access(pool=held).named("l12b_caytaxin_kga_access"),
    Access(pool=riding).named("l12b_caytaxin_kga_transit_access"),
    # Same law, track and ATP budget as free caytaxin. One motor per pair.
    NeuriteTransport(motor=mobile, cargo=held, bound=riding, track=polymer, distal=distal,
                     atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12b_caytaxin_kga_transport"),
)
# Compare matrix KGA sites, glutamate formed and kinesin-1 availability at
# equal KGA message with or without caytaxin. KGA total is precursor plus
# matrix sites plus the three pair states. Caytaxin total adds the same
# three to the l12_atcay balance. Riding pairs also count with motors.
start: dict[Stock, Quantity] = {held: 0 * U, riding: 0 * U, distal: 0 * U}
