"""OmniPath Q9Y478/O00418. PMID 14709557 supports direct AMPK
phosphorylation of eEF2K at Ser398 and increased activity in cells.
PRKAB1 is the beta scaffold. Use the alpha catalytic site of the
existing alpha1-beta1-gamma2 or alpha2-beta1-gamma3 complex.
P54646 supplies the catalytic subunit of CPX-5843. Keep alpha2
conditional as in l10_alpha2. Equal catalytic constants are assumed
to isolate the effect of distinct trimer lifetimes on S398 occupancy.
Assume the supplied CaM-bound cohort is initially S398-unmodified.
Use basal GYS1 phosphorylation scale (0.4/T at unit ATP and AMPK).
Keep the mark until loss in this pulse. Assume a 50% increase in
turnover at fixed substrate affinities. The magnitude and sufficiency
of this site are provisional. Report no effect without CaM-eEF2K.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions import l10_eef2k as e
from runs.contributions.l10_ampk import active
from runs.contributions.l10_alpha2 import active as alpha2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AMPKInput(Component):
    source = __doc__
    trimer: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(rate=activity * trimer * kinase * atp,
                          per_cycle=[move(1, kinase, marked), move(1, atp, adp)],
                          publish_extent=True)


class KinaseAccess(Component):
    source = "Assume both AMPK trimers and loss share a 2/T ceiling."
    kinase: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=limit * kinase, grant=proportional)


marked = cell.stock(cytosol, "cam_eef2k_s398p", U)
parts: tuple[Component, ...] = (
    KinaseAccess(kinase=e.kinase),
    AMPKInput(trimer=active, kinase=e.kinase, marked=marked, atp=atp_c, adp=adp_c),
    AMPKInput(trimer=alpha2, kinase=e.kinase, marked=marked,
              atp=atp_c, adp=adp_c).named("ampk_alpha2_eef2k"),
    e.FactorInactivation(kinase=marked, plain=e.active, methyl=e.modified,
                         blocked=e.blocked, both=e.both, donor=atp_c, spent=adp_c,
                         turnover=1.5 / T).named("eef2k_s398p_activity"),
    degradation(marked, 0.05 / T, source="Match the unmodified kinase lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
