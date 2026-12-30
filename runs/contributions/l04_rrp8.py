"""R-HSA-427528, PMIDs 18485871 and 23897426. NML (RRP8),
SUV39H1 and SIRT1 participate in rDNA silencing. Resolve additional
scaffold assembly from the existing STK38-accessible SUV39H1 pool.
Assume a 1:1 scaffold stable over the short pulse. Group these two
partners first as in the existing eNoSC module. No activity attributed
to RRP8 as an RNA methyltransferase here. Existing RNA competition
and conditional SIRT1 association remain downstream.

At matched STK38 marks compare free SUV39H1 and H3K9me3 with and
without RRP8. With eNoSC induction enabled also follow SIRT1 capture
and 47S supply. One additional RRP8 and SUV39H1 remain in each new
scaffold whether free or carrying SIRT1. Initial preformed scaffold
is distinct from this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_enosc import scaffold
from runs.contributions.l07_stk38 import suv39h1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NmlRecruitment(Component):
    source = "Assume 1 T encounter at unit partners matching STK38 recruitment."
    nml: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    reserve = cycle(rate=association * nml * writer,
                    per_cycle=[move(1, writer, pair), spend(1, nml)], publish_extent=True)


free = cell.stock(nucleus, "available_rrp8", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear RRP8 pulse."),
    degradation(free, 0.05 / T, source="Borrow 20 T SUV39H1 lifetime. Hepatocyte hours unmapped."),
    Access(pool=free).named("rrp8_access"),
    NmlRecruitment(nml=free, writer=suv39h1, pair=scaffold),
)
start: dict[Stock, Quantity] = {free: 0 * U}


# RRP8 (UniProt O43159, GO:0005677) supplies the nucleus pool read by NmlRecruitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rrp8 = measured_lifetime("RRP8", free)
parts = life_rrp8.renew(parts)
start.update(life_rrp8.start)
expression_birth = expression_sources.replace_supply(
    parts, "RRP8", life_rrp8.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
