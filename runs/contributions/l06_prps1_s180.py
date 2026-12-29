"""OPM-P54646-P60891. At matched pentose input compare HPRT1
and NAMPT access to PRPP as calcium recovers active AMPK. Count
PRPS1 sites across competent, ADP-held and phosphomonomer forms.
One phosphorylation costs one ATP to ADP, distinct from ATP to
AMP during PRPP synthesis. Keep PRPS2 separately regulated.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_rbks import prps1
from runs.contributions.l10_alpha2 import active, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PrpsDisassembly(Component):
    source = (
        "PMID 29074724 energy-stressed cell study, PRPS1 S180 "
        "phosphorylation and hexamer disassembly. Extrapolate to "
        "optional human alpha2-beta1-gamma3 AMPK without inferring "
        "regulatory subunit selectivity. Model rapid dissociation "
        "per modified site, remaining sites rapidly reassort. Only "
        "ADP-free sites accessible. Assume 1/T at unit kinase and ATP "
        "as for PLIN2 in dilute limit. No reassembly in this pulse."
    )
    kinase: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * competent * atp,
                 per_cycle=[move(1, competent, monomer), move(1, atp, adp)], publish_extent=True)


monomer = cell.stock(cytosol, "prps1_ps180_monomer", U)
parts: tuple[Component, ...] = (
    PrpsDisassembly(kinase=active, competent=prps1, monomer=monomer, atp=atp_c, adp=adp_c),
    degradation(monomer, 0.05 / T, source="Borrow l01_rbks free PRPS1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {monomer: 0 * U}
