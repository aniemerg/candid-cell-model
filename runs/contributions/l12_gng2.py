"""P59768 GO:0031681 IPI 320098. UniProt P62873 Interaction with
GNAO1 and GNG2, PMID 23461393 membrane spectroscopy of beta1-gamma2
and intact Gi. Keep the dimer intact on exchange. After delivery it
joins the existing beta-gamma pool and loses isoform identity. Equal
access by Go and Gs is a pooled assumption from l12_adrb2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PartnerSupply(Component):
    source = (
        "Preload folded beta and gamma. Lump lipid maturation and membrane "
        "arrival into the second step with buffered lipid supply. Assume "
        "1 T pairing at unit partners and 1 T arrival as for RhoA docking. "
        "Omit subunit loss over the receptor pulse."
    )
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=association * beta * gamma,
                 per_cycle=[spend(1, beta), spend(1, gamma), form(1, paired)])
    insert = flow(source=paired, target=ready, rate=delivery * paired, publish_total=True)


beta = cell.stock(cytosol, "gnb1", U)
gamma = cell.stock(cytosol, "gng2", U)
paired = cell.stock(cytosol, "gnb1_gng2_immature", U)
supply = PartnerSupply(beta=beta, gamma=gamma, paired=paired, ready=partner)
parts: tuple[Component, ...] = (supply,)
# Add gamma instead of preloading partner. Include all trimers in the balance.
start: dict[Stock, Quantity] = {beta: 1 * U, gamma: 0 * U, paired: 0 * U}
