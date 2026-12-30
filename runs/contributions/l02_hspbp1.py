"""Q9NZL4 PMID 15215316. HspBP1 opposes CHIP-mediated
ubiquitination of immature CFTR. Model an exchange interval in
which the chaperone-associated client is unavailable for tagging.
Return it to the same immature pool for DNAJA1 or DNAJA2 capture.
No guaranteed maturation or exclusion of physical CHIP contact.
Compare export and VCP occupancy at fixed STUB1 and DNAJA inputs.
Count one HSPA8 and CFTR per exchange state, ADP already released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_dnaja2 import waiting, client, hspa8, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProtectedExchange(Component):
    source = (
        "Use BAG2 coat exchange scales of 1/(U T) for ADP displacement "
        "and ATP rebinding. Return ATP intact at release. Hydrolysis "
        "occurred at DNAJA2 loading. CHIP transfer is blocked only "
        "while HSPBP1 occupies HSPA8."
    )
    free: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    reload = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=capture * free * waiting,
                   per_cycle=[move(1, waiting, protected), spend(1, free), form(1, adp)])
    retry = cycle(rate=reload * protected * atp,
                  per_cycle=[move(1, protected, immature), form(1, hsc), form(1, free)],
                  publish_extent=True)


free = cell.stock(cytosol, "available_hspbp1", U)
protected = cell.stock(cytosol, "hspbp1_hspa8_cftr_apo", U)
parts: tuple[Component, ...] = (
    ProtectedExchange(free=free, waiting=waiting, protected=protected,
                      hsc=hspa8, immature=client, adp=adp_c, atp=atp_c),
    Access(pool=free).named("hspbp1_access"),
    synthesis(free, 0 * U / T, source="Optional epithelial HSPBP1 supply."),
    degradation(free, 0.05 / T, source="Borrow free BAG2 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, protected: 0 * U}


# HSPBP1 (UniProt Q9NZL4, GO:0140313) supplies the cytosol pool read by ProtectedExchange.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "HSPBP1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
