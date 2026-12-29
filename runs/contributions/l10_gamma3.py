"""A second preassembled alpha1-beta1 kinase population sharing GYS1.

CPX-5842 Description (ECO:0005546 paralogy). PMID 26542978 Fig 7 assayed
FLAG-tagged gamma variants at 5 mM ATP. Unlike gamma2, gamma3 showed little
direct AMP activation. Borrow relative protection potency from half responses
of 120 microM AMP and 980 microM ADP. Absolute U scale assumed.
As for l10_ampk, transfer of GYS1 specificity to this trimer is hypothetical.
Match basal supply and turnover to isolate sensing without inferring
endogenous coexpression. Gamma2 module owns shared target allocation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_ampk import inhibited
from runs.contributions.l06_aars1 import amp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_glycogen import complex_gys1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaThreeBrake(Component):
    source = (
        "Assume one inhibitory phosphate per active complex turns off extension. "
        "Inactive complexes leave the active cohort for this interval. Effective "
        "phosphatase activity gives unprotected AMPK an active lifetime of 2 T."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    potency = parameter(120 / 980, nonnegative=True)
    decay = parameter(0.5 / T, nonnegative=True)
    affinity = parameter(0.5 * U, within=(0.001, 1000))
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    kinase_access = share(active, capacity=ceiling * active, grant=proportional)
    deactivate = flow(
        source=active, target=inactive,
        rate=decay * active * (affinity + atp) / (affinity + atp + potency * adp + signal),
    )
    phosphorylate = cycle(
        rate=activity * active * atp * target,
        per_cycle=[spend(1, atp), form(1, adp), spend(1, target), form(1, inhibited)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ampk_a1b1g3", U)
inactive = cell.stock(cytosol, "deactivated_ampk_a1b1g3", U)
brake = GammaThreeBrake(active=active, inactive=inactive, target=complex_gys1,
                    inhibited=inhibited, atp=atp_c, adp=adp_c, signal=amp)
supply = synthesis(active, 0.1 * U / T, source="Assume replacement of 0.4 U in 4 T including upstream activation.")
parts: tuple[Component, ...] = (
    brake, supply,
    degradation(active, 0.1 / T, source="Assume AMPK lifetime 10 T excluding deactivation."),
    degradation(inactive, 0.1 / T, source="Same assumed AMPK protein lifetime."),
)
# Initially all tracked kinase active.
start: dict[Stock, Quantity] = {active: 0.4 * U, inactive: 0 * U}

