"""Tyr-504 phosphorylation is what puts C3G into the competent pool.

Which step uses the active form: the CRK recruitment and Rap1A exchange of
l11_rapgef1, which draws on its `mobile_rapgef1` pool. This module declares
the unphosphorylated form upstream of that pool and makes the Tyr-504 mark
the gate between them, so the GEF step gains enzyme only while the mark is
being placed.

What changes for the substrate and partner: more competent C3G means more
CRK-C3G recruitment and more Rap1A moved from GDP to GTP in that module,
which its downstream readouts (KRIT1 mobilization, DAB1 competition for
CRK) already respond to. Removing the mark sends the enzyme back to the
unphosphorylated pool, where CRK cannot use it, without destroying any C3G.

Conservation across states: C3G is conserved between the two states. The
mark costs one ATP, released as ADP into the shared l10_exchange pools, and
its removal releases one free phosphate into the shared pool of l10_nak.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * UniProtKB Q13905 (2026_04) PTM: phosphorylation at Tyr-504 enhances
    activity as a Rap guanine nucleotide exchange factor (MEASURED, PMID
    14551197). The direction and the single site come from there.
  * "Enhances activity" is implemented as entry into the competent pool,
    because that is how this cell already encodes C3G activity: l11_rapgef1
    drives recruitment and exchange from `mobile_rapgef1` and nothing else.
    This keeps one exchange implementation and avoids a parallel GEF route
    with its own rate. The cost is that it reads enhancement as all-or-none
    rather than graded; if the cited work reports a fold change on an
    already-active enzyme, a graded form belongs in the owner's rate.
  * Kinase: the PTM line names no kinase, and Tyr-504 is a Src-family site.
    This cell declares no free active SRC pool; the assembled CAS-family
    FAK-Src complex of l01_cass4 is the active Src-containing complex in the
    same adhesion signalling family, and the CAS-CRK-C3G axis is the context
    in which C3G is phosphorylated, so it is read here as the kinase and
    retained as a catalyst. That term ABSORBS kinase identity, including any
    ABL1 contribution, and the local concentration of kinase at the site. It
    is replaceable the moment a free active SRC or ABL1 pool gets one owner.
  * Ownership: l11_rapgef1 owns the competent pool, its access policy, its
    optional pulse, which stays at zero, and its 0.1/T loss. This module
    owns the unphosphorylated pool, its effective supply and its loss, which
    is where newly made C3G now enters: unphosphorylated, before the mark.
    ASSUMED 1 U steady state from 0.1 U/T supply against 0.1/T loss,
    matching the owner's lifetime so neither state is favoured by turnover.
    No copy number is supplied with this annotation, so the amount is
    unknown, not zero.
  * Rates: ASSUMED 1/(U^2 T) effective marking at unit kinase, substrate and
    ATP, BORROWED from the LKB1 priming scale of l05_gamma1; ASSUMED
    effective 0.2/T removal, a 5 T marked dwell, absorbing the unassigned
    tyrosine phosphatase activity on this site, which has no owner here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cass4 import active as kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rapgef1 import enzyme as competent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TyrosineActivation(Component):
    """The Tyr-504 mark moves C3G into the competent pool and back out.

    The kinase complex is retained, one ATP is spent per mark, and the
    effective phosphatase returns the enzyme with one free phosphate.
    """
    source = __doc__
    kinase: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.2 / T, nonnegative=True)
    mark = cycle(rate=marking * kinase * unmarked * atp,
                 per_cycle=[move(1, unmarked, competent), move(1, atp, adp)],
                 publish_extent=True)
    reverse = cycle(rate=removal * competent,
                    per_cycle=[move(1, competent, unmarked), form(1, pi)], publish_extent=True)


unmarked = cell.stock(cytosol, "unphosphorylated_rapgef1", U)
parts: tuple[Component, ...] = (
    TyrosineActivation(kinase=kinase, unmarked=unmarked, competent=competent, atp=atp_c,
                       adp=adp_c, pi=phosphate_c).named("l11_rapgef1_y504_activation"),
    # Marking and loss both draw on the unphosphorylated pool.
    Access(pool=unmarked).named("l11_rapgef1_unmarked_access"),
    synthesis(unmarked, 0.1 * U / T,
              source="Assumed effective C3G supply entering as the unphosphorylated form, "
                     "balancing 0.1/T loss at a 1 U pool."),
    degradation(unmarked, 0.1 / T,
                source="Match the 10 T C3G lifetime used for the competent pool in l11_rapgef1."),
)
# C3G starts unphosphorylated at its assumed steady state, so the competent
# pool and every Rap1A exchange depend on the kinase complex being supplied.
start: dict[Stock, Quantity] = {unmarked: 1 * U}
