"""Q8N4N8. Resolve prometaphase localization and activity separately.

PMID 22535524 identifies PLK1-dependent S204 for kinetochore
localization and T125 for correction activity. Choose an illustrative
S204-first order and assume immediate local availability after the
first transfer. Only doubly marked motor turns over attachments.
Treat unbridged l01_knl.attached as a susceptible pool during an
early pulse and reuse l01_bridge reset products. No estimate of the
frequency of erroneous attachments, no extra tubulin produced.

Compare CKAP5 protection and renewed corona loading at matched PLK1
and differing second transfer rates. Sum the three KIF2B states.
Local and active hold one and two phosphates respectively. Assume
stable marks until pulse end and one additional ATP per effective
attachment turnover. Each reset returns one KNL1 and MIS12:NDC80 site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l01_gravin import free, atp_c, adp_c
from runs.contributions.l01_knl import attached, sites, knl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorLicensing(Component):
    source = (
        "Assume common 1/T PLK1 turnover for these two requests "
        "and 1 U ATP and client midpoints. Other PLK1 routes compete "
        "through ATP and kinase localization. Use 1/T effective motor "
        "turnover with unit ATP and attachment midpoints."
    )
    kinase: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relative = parameter(1, nonnegative=True)
    work = parameter(1 / T, nonnegative=True)
    fuel = atp / (1 * U + atp)
    hazard = turnover * kinase * fuel / (1 * U + mobile + relative * local)
    recruit = cycle(rate=hazard * mobile, per_cycle=[move(1, mobile, local), move(1, atp, adp)])
    license = cycle(rate=hazard * relative * local,
                    per_cycle=[move(1, local, active), move(1, atp, adp)])
    reset = cycle(rate=work * active * fuel * exposed / (1 * U + exposed), publish_extent=True,
                  per_cycle=[move(1, exposed, site), form(1, scaffold), move(1, atp, adp), form(1, pi)])


mobile, local, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_kif2b", "kinetochore_kif2b_ps204", "kinetochore_kif2b_ps204_pt125",
))
parts: tuple[Component, ...] = (
    MotorLicensing(kinase=free, mobile=mobile, local=local, active=active, exposed=attached,
                   site=sites, scaffold=knl, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=mobile).named("mobile_kif2b_access"),
    synthesis(mobile, 0 * U / T, source="Optional mobile motor pulse."),
    degradation(mobile, 0.1 / T, source="Assume 10 T free lifetime as for PLK1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# KIF2B (UniProt Q8N4N8, GO:0003777) supplies the cytosol pool read by MotorLicensing.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "KIF2B", mobile, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
