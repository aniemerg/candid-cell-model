"""Matrix substrate-level phosphorylation competes with ATP synthase.

R03 Q9P2R7 GO:0004775 (IEA 733236) gives the ligation direction. Follow
the ATP-producing TCA direction of GO:0009361 (NAS 733297) during the
finite succinyl-CoA pulse from MMUT. Ignore reversal, product inhibition
and GDP-specific ligase. ATP + ADP, succinyl-CoA + CoA and the four-carbon
skeleton each balance within this reaction. The free CoA is available to PDC.

Use the forward saturation terms of Berndt et al. CARDIOKIN1 supplement
p.21, scs-atp, omitting its additional phosphate activation. The Pi Km
of 2.26 mM comes from pigeon enzyme (BRENDA 6.2.1.4 ref 651897, 30 C,
pH 8). Borrow it assuming 1 U corresponds locally to 1 mM Pi. ADP and
succinyl-CoA half scales and turnover are illustrative. No volume calibration.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_propionyl import succinyl
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixSubstratePhosphorylation(Component):
    source = (
        "Q9P2R7 SUCLA2 in active SUCLG1-SUCLA2 heterodimer. Assume 1/T maximal "
        "turnover, limiting substrate scales near the modeled pulse size. "
        "Share available Pi and ADP with respiratory phosphorylation."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    k_pi = parameter(2.26 * U, within=(0.001, 1000))
    k_adp = parameter(0.5 * U, within=(0.001, 1000))
    k_donor = parameter(0.25 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    adp_access = share(adp, capacity=ceiling * adp, grant=proportional)
    pi_access = share(pi, capacity=ceiling * pi, grant=proportional)
    transfer = cycle(
        rate=turnover * active * donor / (donor + k_donor) * adp / (adp + k_adp) * pi / (pi + k_pi),
        per_cycle=[spend(1, donor), spend(1, adp), spend(1, pi),
                   form(1, product), form(1, free), form(1, atp)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_suclg1_sucla2", U)
ligase = MatrixSubstratePhosphorylation(
    active=active, donor=succinyl, product=succinate, free=coa, adp=adp_m, atp=atp_m, pi=phosphate,
)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced import and assembly at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume mean lifetime 20 T, long relative to pulse.")
parts: tuple[Component, ...] = (ligase, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
