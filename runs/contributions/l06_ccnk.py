"""O75909 PMID 22012619. Compare U2AF capture and CTD reset
at matched free cyclin K with varied CDK12 and CDK13 input.
Count one cyclin per assembled pair. Supply unassembled subunits
as finite additions to the existing CDK13 background. Both
kinases write to the same effective Ser2 label register. Keep
the shared clearance and do not duplicate polymerase or RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_cdk13 as ctd
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CyclinPartition(Component):
    source = (
        "CPX-359 and PMID 24662513. Assume 1:1 assembly of "
        "competent subunits stable until loss, equal 1/(U T) "
        "capture. Borrow CDK13 preference for Ser7-primed sites "
        "and nominal 0.5/T hazard at unit CDK12 and ATP. Count "
        "one ATP to ADP on the CDK12 branch, leaving existing "
        "CDK13 buffered. Effective label only, no residue map."
    )
    cyclin: Stock = reads_amount(U)
    twelve: Stock = reads_amount(U)
    thirteen: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    label: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    recruit12 = cycle(rate=capture * cyclin * twelve,
                      per_cycle=[move(1, twelve, first), spend(1, cyclin)], publish_extent=True)
    recruit13 = cycle(rate=capture * cyclin * thirteen,
                      per_cycle=[move(1, thirteen, second), spend(1, cyclin)], publish_extent=True)
    _free = ctd.unlabelled.of(ctd.kinase.priming * productive, label)
    mark = cycle(rate=activity * first * atp * _free,
                 per_cycle=[move(1, atp, adp), form(1, label)], publish_extent=True)


cyclin, twelve, thirteen, active = states = tuple(cell.stock(nucleus, name, U) for name in (
    "free_cyclin_k", "free_cdk12", "free_cdk13", "active_cdk12_cyclin_k",
))
parts: tuple[Component, ...] = (
    CyclinPartition(cyclin=cyclin, twelve=twelve, thirteen=thirteen, first=active, second=ctd.cdk13,
                    productive=ctd.ac.productive, label=ctd.labelled, atp=atp_c, adp=adp_c),
    degradation(active, 0.1 / T, source="Match free active CDK13 pair lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
