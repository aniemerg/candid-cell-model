"""An illustrative cytosolic AMPK brake on glycogen extension.

CPX-5786 Description (ECO:0005546, paralogy). PMID 26542978, FLAG-tagged
gamma isoform complexes in cell-free assays, supports ADP protection
from Thr172 dephosphorylation, not direct allosteric activation by ADP.
Assume competition with ATP, half protection at ADP = ATP + 0.5 U,
and equal AMP potency. PMID 22233421 reports recombinant AMPK phosphorylation of
recombinant GYS1. Transfer to alpha1-beta1-gamma2 is hypothetical.
PMID 15561936 implicates alpha2 in mouse muscle, so this is no assignment
of the dominant muscle isoform. All rates and amounts are assumed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l06_aars1 import amp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_glycogen import complex_gys1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnergyBrake(Component):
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
    decay = parameter(0.5 / T, nonnegative=True)
    affinity = parameter(0.5 * U, within=(0.001, 1000))
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    kinase_access = share(active, capacity=ceiling * active, grant=proportional)
    target_access = share(target, capacity=ceiling * target, grant=proportional)
    deactivate = flow(
        source=active, target=inactive,
        rate=decay * active * (affinity + atp) / (affinity + atp + adp + signal),
    )
    # Near-tenfold AMP ceiling at 5 mM ATP (PMID 26542978), assumed half response as above.
    phosphorylate = cycle(
        rate=activity * active * atp * target * (1 + 9 * signal / (signal + affinity + atp)),
        per_cycle=[spend(1, atp), form(1, adp), spend(1, target), form(1, inhibited)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ampk_a1b1g2", U)
inactive = cell.stock(cytosol, "deactivated_ampk_a1b1g2", U)
inhibited = cell.stock(cytosol, "inhibited_gyg1_gys1", U)
brake = EnergyBrake(active=active, inactive=inactive, target=complex_gys1,
                    inhibited=inhibited, atp=atp_c, adp=adp_c, signal=amp)
supply = synthesis(active, 0.1 * U / T, source="Assume replacement of 0.4 U in 4 T including upstream activation.")
parts: tuple[Component, ...] = (
    brake, supply,
    degradation(active, 0.1 / T, source="Assume AMPK lifetime 10 T excluding deactivation."),
    degradation(inactive, 0.1 / T, source="Same assumed AMPK protein lifetime."),
    degradation(inhibited, 0.2 / T, source="Match active GYG1-GYS1 turnover."),
)
# Initially all tracked kinase active and no inhibited synthase.
start: dict[Stock, Quantity] = {active: 0.4 * U, inactive: 0 * U, inhibited: 0 * U}

