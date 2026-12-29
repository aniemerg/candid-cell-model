"""PKA beta competes with alpha for PKIG and with AMPK for mTORC1.

P22694 RHEA:17989. PMID 31112131 supports PKA phosphorylation of
Raptor Ser791 and reduced mTORC1 activity. Attribute one effective
route to beta without inferring isoform specificity. Assume the
marked fraction becomes inactive but stays membrane-associated.
Compare l06_gator message availability at equal cAMP drive. Count
the inhibited complex in total mTORC1, distinct from dual AMPK marks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l03_pkig as alpha, l06_gator as rag
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RaptorSer791(Component):
    source = (
        "Assume effective 1 T phosphorylation at unit ATP and free "
        "kinase as for each AMPK mark. Borrow 2 T dephosphorylation "
        "from l09_raptor with direct recovery on the membrane. Mg, "
        "phosphatase, water and protons buffered."
    )
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * active * atp,
                 per_cycle=[move(1, active, inhibited), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=reset * inhibited, per_cycle=[move(1, inhibited, active), form(1, pi)])


resting = cell.stock(cytosol, "resting_pka_beta", U)
active = cell.stock(cytosol, "active_pka_beta", U)
bound = cell.stock(cytosol, "pkig_pka_beta", U)
inhibited = cell.stock(cytosol, "mtorc1_raptor_pser791", U)
# Transfer alpha activation and PKIG association assumptions to beta.
# Include bound in both catalytic beta and PKIG totals.
gate = alpha.PKAGating(resting=resting, signal=alpha.camp, active=active,
                       inhibitor=alpha.inhibitor, bound=bound).named("pka_beta_release")
switch = RaptorSer791(kinase=active, active=rag.active, inhibited=inhibited,
                      atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    gate, switch, Access(pool=alpha.inhibitor).named("pkig_access"),
    synthesis(resting, 0.025 * U / T, source="Assume half the PKA alpha supply."),
    degradation(resting, 0.05 / T, source="Borrow resting PKA alpha lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {resting: 0.5 * U, active: 0 * U, bound: 0 * U, inhibited: 0 * U}
