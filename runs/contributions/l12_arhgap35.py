"""Q9NRY4. PMC1635390, fibroblast adhesion to fibronectin:
Arg phosphorylation promotes p190A association with p120RasGAP
and membrane recruitment. Model Y1105 as the effective mark.
Increase access to RhoA, leaving intrinsic GAP chemistry unchanged.
Use an early adhesion pulse before phosphotyrosine removal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_rasa1 import active
from runs.contributions.l12_rnd3 import gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArgRecruitment(Component):
    source = (
        "Assume one RASA1 per marked GAP and temporary partition "
        "from NRAS encounters, without direct catalytic inhibition. "
        "Assume 1 T marking and capture at 1 U partners, 2 T residence. "
        "Borrow basal l12_rnd3 clearance for unbound marked GAP and "
        "assume twofold local enrichment on recruitment. Existing "
        "RND3 component keeps all unmodified basal activity."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    recruiter: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)])
    recruit = cycle(rate=binding * recruiter * marked,
                    per_cycle=[move(1, marked, localized), spend(1, recruiter)])
    leave = cycle(rate=release * localized,
                  per_cycle=[move(1, localized, marked), form(1, recruiter)])
    reset = cycle(rate=activity * (marked + 2 * localized) * loaded,
                  per_cycle=[move(1, loaded, resting), form(1, pi)], publish_extent=True)


arg, marked, localized = (cell.stock(cytosol, key, U) for key in (
    "adhesion_active_abl2", "arhgap35_py1105", "membrane_arhgap35_py1105_rasa1",
))
parts: tuple[Component, ...] = (
    ArgRecruitment(kinase=arg, plain=gap, marked=marked, recruiter=active, localized=localized,
                   loaded=signal, resting=membrane, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(arg, 0 * U / T, source="Optional competent ABL2 supply at adhesions."),
    degradation(arg, 0.1 / T, source="Assume 10 T active lifetime matching free p190A."),
)
# Compare RhoA and NRAS reset at fixed RASA1 across Arg inputs.
# Marked and localized retain one phosphate, only localized holds RASA1.
start: dict[Stock, Quantity] = {arg: 0 * U, marked: 0 * U, localized: 0 * U}
