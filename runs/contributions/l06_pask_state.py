"""PASK regulation, Q96RG2. PMID 11459942 reported activation-loop
autophosphorylation effects. PMC3003402 found human kinase activity
without that phosphorylation. Do not require a loop phosphate.
PMC6534978, mammalian cells and purified mTORC1, instead supports
direct multisite stimulation. Resolve one representative transfer,
a lower bound on ATP use. Do not interpret an activity reporter
autophosphorylation site as the trigger.

Use the existing active stock for the strongly active state. Compare
equal initial PASK in the basal state against matched mTORC1 input.
Extrapolate stimulation to GYG1:GYS1 inhibition. Each newly activated
PASK retains one phosphate through its existing loss route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l05_pask as p, l06_gator as upstream
from runs.contributions.l06_bp1_priming import deptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PaskControl(Component):
    source = (
        "Borrow l05_bdnf_s6 unit activation and 50 percent maximal "
        "DEPTOR inhibition. Assume basal PASK retains half the GYS1 "
        "turnover and that activation persists over a short pulse."
    )
    mtor: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activate = parameter(1 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    _available = mtor * (1 - 0.5 * inhibitor / (1 * U + inhibitor))
    prime = cycle(rate=activate * _available * basal * atp,
                  per_cycle=[move(1, basal, active), move(1, atp, adp)], publish_extent=True)
    inhibit = cycle(rate=residual * p.reaction.activity * basal * target * atp,
                    per_cycle=[move(1, target, inhibited), move(1, atp, adp)], publish_extent=True)


basal = cell.stock(cytosol, "basal_pask", U)
parts: tuple[Component, ...] = (
    PaskControl(mtor=upstream.active, inhibitor=deptor, basal=basal, active=p.active,
                target=p.complex_gys1, inhibited=p.inhibited, atp=p.atp_c, adp=p.adp_c),
    Access(pool=basal).named("basal_pask_access"),
    degradation(basal, 0.1 / T, source="Match active PASK loss. Use a finite basal input."),
)
start: dict[Stock, Quantity] = {basal: 0 * U}
