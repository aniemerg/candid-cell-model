"""Q9BVG8. PMC4244195 links KIFC3-dependent USP47 recruitment
to reduced K48 tagging of E-cadherin in Caco-2 cells. Assume a
polarized epithelium with CAMSAP3-anchored junctional minus ends.
Use the existing K48 substrate as a proxy. Direct editing of the
MDM2-bound cohort and chain length are modeling choices.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_cdh1_tag import stages, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionDelivery(Component):
    source = (
        "Assume dilute cargo, rapid motor reuse, track half scale 1 U "
        "and one ATP per effective step at 1/T per motor with unit "
        "ATP and cargo on abundant tracks. Allow 2 T residence. "
        "Pool three hydrolyses at 1/3 per T per enzyme at unit substrate, "
        "buffer water and retain MDM2 and beta-catenin on CDH1."
    )
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    editing = parameter((1 / 3) / (U * T), nonnegative=True)
    deliver = cycle(rate=transit * motor * mobile * atp * track / (1 * U + track),
                    per_cycle=[move(1, mobile, local), move(1, atp, adp), form(1, pi)])
    return_to_pool = flow(source=local, target=mobile, rate=off * local)
    rescue = cycle(rate=editing * local * tagged,
                   per_cycle=[move(1, tagged, unmarked), form(3, ub)], publish_extent=True)


motor, mobile, local = (cell.stock(cytosol, label, U) for label in (
    "active_kifc3", "mobile_usp47", "junctional_usp47",
))
parts: tuple[Component, ...] = (
    JunctionDelivery(motor=motor, track=polymer, mobile=mobile, local=local, tagged=stages[-1],
                     unmarked=bound, ub=ubiquitin, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=stages[-1]).named("junctional_k48_cdh1_access"),
    Access(pool=mobile).named("kifc3_usp47_access"),
    *(synthesis(s, 0 * U / T, source="Optional polarized epithelial supply.") for s in (motor, mobile)),
    *(degradation(s, 0.05 / T, source="Assume 20 T free lifetime.") for s in (motor, mobile)),
)
# Compare endosomal entry across motor pulses. Count local and mobile
# USP47 together and three Ub per rescued complex in the free pool.
start: dict[Stock, Quantity] = {motor: 0 * U, mobile: 0 * U, local: 0 * U}


# KIFC3 (UniProt Q9BVG8, GO:0003777) supplies the cytosol pool read by JunctionDelivery.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "KIFC3", motor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
