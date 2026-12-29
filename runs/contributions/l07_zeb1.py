"""Couple a productive ZEB1 promoter cohort to CDH1 transcription.

R-HSA-9764741. In human corneal epithelial cells reduced ZEB1 raises
CDH1 RNA (doi:10.1038/s42003-023-04831-0 Fig 4h). In this optional
context treat l04_prdm14's ZEB1 reporter as an endogenous precursor
proxy. Keep PRDM14 off outside its supported context. By default the
reporter remains a reporter. Compare productive export with and without
ZEB1 binding. Each bound ZEB1 reserves one shared CDH1 promoter, reducing
basal output available for export in l05_mir10b.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, translation as tr
from runs.contributions.l04_prdm14 import rna
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ZEB1Export(Component):
    source = "Assume 1/T export as for CDH1 only in a productive epithelial context."
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    productive_export = parameter(0 / T, nonnegative=True)
    export = flow(source=precursor, target=mature, rate=productive_export * precursor)


class ZEB1Binding(PromoterBinding):
    source = "R-HSA-9764741. Assume ZEB2-like access and 2 T mean promoter residence."


message = cell.stock(cytosol, "zeb1_mrna", U)
inactive = cell.stock(cytosol, "zeb1_inactive_mrna", U)
engaged = cell.stock(cytosol, "zeb1_ribosomes", U)
free = cell.stock(nucleus, "free_zeb1", U)
bound = cell.stock(nucleus, "cdh1_zeb1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, free, bound)}
parts: tuple[Component, ...] = (
    ZEB1Export(precursor=rna, mature=message),
    tr.MessageDecay(message=message, inactive=inactive).named("zeb1_decay"),
    # Assume rapid import of completed chains and protection during promoter residence.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_zeb1"),
    degradation(free, 0.1 / T, source="Assume 10 T mean free nuclear lifetime."),
    RemodelerAccess(pool=free).named("zeb1_access"),
    ZEB1Binding(free=free, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
)
