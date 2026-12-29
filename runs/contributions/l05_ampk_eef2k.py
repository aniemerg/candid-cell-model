"""OmniPath Q9Y478/O00418. PMID 14709557 supports direct AMPK
phosphorylation of eEF2K at Ser398 and increased activity in cells.
PRKAB1 is the beta scaffold. Use the alpha catalytic site of the
existing alpha1-beta1-gamma2 and both beta1-gamma3 complexes.
P54646 supplies the catalytic subunit of CPX-5843. Keep alpha2
conditional as in l10_alpha2. Q9UGI9 is regulatory. PMID 26542978
reports little direct AMP activation of gamma3 complexes at 5 mM
ATP. Borrow l10_ampk's tenfold gamma2 ceiling and illustrative
0.5 U offset, with equal basal activities and no gamma3 allosteric
boost. Upstream phosphatase protection stays with trimer owners.
Assume the supplied CaM-bound cohort is initially S398-unmodified.
Use basal GYS1 phosphorylation scale (0.4/T at unit ATP and AMPK).
Keep the mark until loss in this pulse. Assume a 50% increase in
turnover at fixed substrate affinities. The magnitude and sufficiency
of this site are provisional. Report no effect without CaM-eEF2K.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions import l10_eef2k as e
from runs.contributions.l10_ampk import active
from runs.contributions.l10_gamma3 import active as gamma3
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_alpha2 import active as alpha2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


def _ampk_input(default_boost: int) -> type[Component]:
    # A port takes a stock, never a rate, and a subclass cannot change a rate
    # its parent's cycle already reads. Build one class per default boost.
    class AMPKInput(Component):
        source = __doc__
        trimer: Stock = reads_amount(U)
        kinase: Stock = reads_amount(U)
        marked: Stock = reads_amount(U)
        atp: Stock = reads_amount(U)
        adp: Stock = reads_amount(U)
        signal: Stock = reads_amount(U)
        boost = parameter(default_boost, nonnegative=True)
        _activation = 1 + boost * signal / (signal + 0.5 * U + atp)
        activity = parameter(0.4 / (U * U * T), nonnegative=True)
        phosphorylate = cycle(rate=activity * trimer * kinase * atp * _activation,
                              per_cycle=[move(1, kinase, marked), move(1, atp, adp)],
                              publish_extent=True)

    return AMPKInput


BoostedInput = _ampk_input(9)
AMPKInput = _ampk_input(0)


class MarkedInactivation(Component):
    # l10_eef2k.FactorInactivation with the Ser398 form's 1.5/T turnover.
    # The kinetics are restated because the parent's rate cannot be overridden.
    source = e.FactorInactivation.source + " Ser398-marked kinase: assume 1.5/T."
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1.5 / T, nonnegative=True)
    _capacity = turnover * kinase * donor / (1 * U + donor) / (1.2 * U + plain + methyl)
    mark = cycle(rate=_capacity * plain,
                 per_cycle=[move(1, plain, blocked), move(1, donor, spent)], publish_extent=True)
    mark_methyl = cycle(rate=_capacity * methyl,
                        per_cycle=[move(1, methyl, both), move(1, donor, spent)], publish_extent=True)


class KinaseAccess(Component):
    source = "Assume all AMPK trimers and loss share a 2/T ceiling."
    kinase: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=limit * kinase, grant=proportional)


marked = cell.stock(cytosol, "cam_eef2k_s398p", U)
parts: tuple[Component, ...] = (
    KinaseAccess(kinase=e.kinase).named("eef2k_ampk_access"),
    BoostedInput(trimer=active, kinase=e.kinase, marked=marked,
                 atp=atp_c, adp=adp_c, signal=amp).named("ampk_gamma2_eef2k"),
    AMPKInput(trimer=gamma3, kinase=e.kinase, marked=marked,
              atp=atp_c, adp=adp_c, signal=amp).named("ampk_alpha1_gamma3_eef2k"),
    AMPKInput(trimer=alpha2, kinase=e.kinase, marked=marked,
              atp=atp_c, adp=adp_c, signal=amp).named("ampk_alpha2_eef2k"),
    MarkedInactivation(kinase=marked, plain=e.active, methyl=e.modified,
                       blocked=e.blocked, both=e.both, donor=atp_c,
                       spent=adp_c).named("eef2k_s398p_activity"),
    degradation(marked, 0.05 / T, source="Match the unmodified kinase lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
