"""A1L390. PMID 27555588 links nascent actin binding to local RAC1
and CDC42 activation. Model the Arp2/3 branch cohort only. The CDC42
output can recruit more Arp2/3 through l01_cdgap. Existing reset
mechanisms remain responsible for both GTPases.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_arp import bound, branching
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_armus import rac
from runs.contributions import l11_fgd5 as cdc
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GrowthRecruitment(Component):
    source = (
        "Approximate new sides by the branch addition request before "
        "monomer allocation, potentially high during competition. Use "
        "one recruitment opportunity per added U and a 1 T active "
        "window before dissociation. Assume nonexclusive sites. No "
        "additional actin incorporation or removal on GEF binding."
    )
    branch: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    recruitment = parameter(1 / U, nonnegative=True)
    aging = parameter(1 / T, nonnegative=True)
    _growth = branching.elongation * branch * monomer
    bind = flow(source=mobile, target=local, rate=recruitment * mobile * _growth)
    leave = flow(source=local, target=mobile, rate=aging * local)


class EdgeExchange(Component):
    source = (
        "Assume dilute substrates and equal l12_kalrn exchange scales "
        "of 1/T per GEF with unit substrate and GTP. One GDP released "
        "per GTP captured. No GEF loss during exchange."
    )
    local: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    switch = cycle(rate=activity * local * resting * donor,
                   per_cycle=[move(1, resting, active), move(1, donor, released)], publish_extent=True)


mobile = cell.stock(cytosol, "mobile_plekhg3", U)
local = cell.stock(cytosol, "nascent_actin_plekhg3", U)
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("mobile_plekhg3_access"),
    GrowthRecruitment(branch=bound, monomer=actb_protein, mobile=mobile, local=local),
    EdgeExchange(local=local, resting=inactive, active=rac, donor=gtp, released=gdp).named("plekhg3_rac1"),
    EdgeExchange(local=local, resting=cdc.gdp, active=cdc.gtp, donor=gtp, released=gdp).named("plekhg3_cdc42"),
    synthesis(mobile, 0 * U / T, source="Optional protrusive pulse with no sustained supply."),
    degradation(mobile, 0.1 / T, source="Borrow Kalirin free lifetime, protect bound GEF."),
)
# Compare ARMUS capture and Arp recruitment at fixed GEF and different
# monomer inputs. Track mobile plus local with free turnover.
start: dict[Stock, Quantity] = {mobile: 0 * U, local: 0 * U}
