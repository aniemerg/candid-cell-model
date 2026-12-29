"""R-HSA-163689. In a conditional hepatic cohort compare nuclear
MLX occupancy and PKLR delivery at fixed G6P and different cytosolic
Xu5P. Transfer one inhibitory phosphate to Pi per dephosphorylation.
Retain both free forms in the balance, then one ChREBP per MLX
dimer and two per tandem promoter unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_rpel1 import xylulose
from runs.contributions.l04_mlx import chrebp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ChrebpReset(Component):
    source = (
        "PMID 12721358 rat liver phosphopeptide assays and B-delta "
        "immunoreactivity. Assume cytosolic A:B55delta:C trimer and "
        "a single Ser196-equivalent import mark. Select a permissive "
        "DNA-binding state. Xu5P stimulation is a hypothesis, not "
        "required for import. Assume 2-fold ceiling at 1 U midpoint "
        "with 1/T basal hazard at 1 U enzyme, buffered water and "
        "1 T net transit. Hold other glucose responses unchanged."
    )
    trimer: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    boost = parameter(1, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    reset = cycle(rate=activity * trimer * marked * (1 + boost * signal / (1 * U + signal)),
                  per_cycle=[move(1, marked, ready), form(1, phosphate)], publish_extent=True)
    enter = flow(source=ready, target=nuclear, rate=transit * ready, publish_total=True)


trimer, marked, ready = states = tuple(cell.stock(cytosol, name, U) for name in (
    "soluble_pp2a_b55delta", "chrebp_import_inhibited", "chrebp_import_ready",
))
parts: tuple[Component, ...] = (
    ChrebpReset(trimer=trimer, signal=xylulose, marked=marked, ready=ready,
                nuclear=chrebp, phosphate=phosphate_c),
    synthesis(trimer, 0 * U / T, source="Optional assembled hepatic B55delta cohort."),
    degradation(trimer, 0.1 / T, source="Assume intact trimer lifetime 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
