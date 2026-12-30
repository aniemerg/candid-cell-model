"""Nuclear PAK1IP1 limits the MDM2 available to initiate p53 tagging.

PMC3064775, human cultured cells, reports association and reduced
MDM2-dependent p53 ubiquitination. Resolve only the direct association
arm. The separate RPL5/RPL11 response to failed ribosome biogenesis
is not inferred from free PAK1IP1 levels. The accessible fraction in
normal cells is uncertain, so supply this cohort only as an input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_arf import mdm
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Mdm2Retention(Component):
    source = (
        "Q9NWT1. Assume 1:1 reversible retention of intact unmodified "
        "ligase with other clients excluded. Use illustrative 1 T "
        "encounter at unit inputs and 2 T residence as for CDH1."
    )
    available: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * available * partner,
                 per_cycle=[spend(1, available), spend(1, partner), form(1, retained)])
    release = cycle(rate=off * retained,
                    per_cycle=[spend(1, retained), form(1, available), form(1, partner)],
                    publish_extent=True)


free = cell.stock(nucleus, "accessible_pak1ip1", U)
bound = cell.stock(nucleus, "pak1ip1_mdm2", U)
parts: tuple[Component, ...] = (
    Mdm2Retention(available=mdm, partner=free, retained=bound),
    Access(pool=free).named("pak1ip1_access"),
    synthesis(free, 0 * U / T, source="Optional accessible cohort as in ARF."),
    degradation(free, 0.1 / T, source="Borrow ARF loss. No hepatocyte hours to T mapping."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}


# PAK1IP1 (UniProt Q9NWT1, GO:0042273) supplies the nucleus pool read by Mdm2Retention.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_pak1ip1 = measured_lifetime("PAK1IP1", free)
parts = life_pak1ip1.renew(parts)
start.update(life_pak1ip1.start)
expression_birth = expression_sources.replace_supply(
    parts, "PAK1IP1", life_pak1ip1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
