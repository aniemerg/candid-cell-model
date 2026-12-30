"""Compare HSPA8 availability and clathrin return with GAK pulses.

O14976 PMID 10625686 supports the nonneuronal J-domain role with
Hsc70. Model the experimentally supported ATP debit for HSPA8
uncoating. The generic kinase annotation does not identify a specific
serine substrate at these EPN3 pits. No additional phosphate transfer
is inferred. Assume equivalent encounter and release scales to
DNAJC6. Use an EPN3 pulse with no DNAJC6 for the nonneuronal case.

Count the bound intermediate once in ATP, GAK, HSPA8, EPN3,
phosphoinositide and clathrin balances. Follow lattice supply to AP1B.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_auxilin import AuxilinRecruitment
from runs.contributions.l11_epn3 import coated, membrane
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GakAccess(Component):
    source = "Allow two free GAK pools/T for recruitment and turnover, protecting bound GAK."
    enzyme: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)


active = cell.stock(cytosol, "free_gak", U)
bound = cell.stock(cytosol, "epn3_coated_vesicle_gak_hspa8_atp", U)
route = AuxilinRecruitment(sites=coated, auxilin=active, hsc=hspa8, atp=atp_c, bound=bound,
                           adp=adp_c, pi=phosphate_c, coat=lattice, recycled=membrane).named("gak_uncoat")
supply = synthesis(active, 0 * U / T, source="Conditional nonneuronal pulse.")
loss = degradation(active, 0.05 / T, source="Borrow free DNAJC6 lifetime. Hepatocyte hours unmapped.")
parts: tuple[Component, ...] = (GakAccess(enzyme=active), route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}


# GAK (UniProt O14976, RHEA:17989) supplies the cytosol pool read by AuxilinRecruitment.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_gak = measured_lifetime("GAK", active)
parts = life_gak.renew(parts)
start.update(life_gak.start)
expression_birth = expression_sources.replace_supply(
    parts, "GAK", life_gak.arrival, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
