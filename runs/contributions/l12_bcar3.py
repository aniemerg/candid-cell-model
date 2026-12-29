"""PMID 22081014, NSP-Cas structural interactions. PMC8266394
reports BCAR3 Y117 and SH2 dependence of Cas phosphorylation.
Supply already phosphorylated, SH2-competent BCAR3 without assigning
its upstream kinase. Test the available adhesion Src cohort as the
catalyst on bound BCAR1. Short pulse before SOCS6-mediated turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_cas import cas, bridged
from runs.contributions.l10_ptpn12 import bare
from runs.contributions.l12_met_pxn import enzyme
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CasRecovery(Component):
    source = (
        "Assume a 1:1 BCAR3 complex with either Cas state. Borrow 2 T "
        "adhesion residence and use IPP as a local adhesion proxy as in "
        "l02_cas. Assume a 1 U half-effect for Src access through this "
        "alternative recruitment route and 1 T per exposed site at unit "
        "kinase and ATP. Release before SH2D3C assembly or PTPN12 reset."
    )
    adaptor: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    src: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(adaptor, capacity=limit * adaptor, grant=proportional)
    partition = share(pair, capacity=limit * pair, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * adaptor * plain,
                 per_cycle=[move(1, plain, pair), spend(1, adaptor)])
    leave = cycle(rate=release * pair, per_cycle=[move(1, pair, plain), form(1, adaptor)])
    modify = cycle(rate=transfer * src * pair * atp * contacts / (contacts + 1 * U),
                   per_cycle=[move(1, pair, ready), move(1, atp, adp)], publish_extent=True)
    capture = cycle(rate=association * adaptor * modified,
                    per_cycle=[move(1, modified, ready), spend(1, adaptor)])
    detach = cycle(rate=release * ready, per_cycle=[move(1, ready, modified), form(1, adaptor)])


adaptor = cell.stock(cytosol, "available_bcar3_py117", U)
pair = cell.stock(cytosol, "bcar3_dephospho_cas", U)
ready = cell.stock(cytosol, "bcar3_phospho_cas", U)
parts: tuple[Component, ...] = (
    CasRecovery(adaptor=adaptor, plain=bare, modified=cas, pair=pair, ready=ready,
                src=enzyme, contacts=bridged, atp=atp_c, adp=adp_c),
)
# Compare CRK assembly with varying BCAR3 at fixed PTPN12 and Src.
# Count both pairs in Cas and BCAR3 totals, only ready in phospho-Cas.
start: dict[Stock, Quantity] = {adaptor: 0 * U, pair: 0 * U, ready: 0 * U}
