"""Supply ketogenic HMGCS2 from a PPARA-responsive promoter.

R-HSA-1989760. PMID 19710929 (primary human and mouse hepatocytes,
Wy14643) names HMGCS2 among known PPARalpha targets induced in both
species. PMID 12505311 reports that enzymes at rate-limiting steps and
branch points of ketone body formation respond to PPARalpha in HepG2
cells with raised receptor. Borrow direction only, with no fold
change. Select free NCOA1 as the one coactivator and pool the other
listed cofactors as permissive.

l03_hmgcs2 keeps its optional effective supply at zero by default, so
scaling that supply would do nothing. Translate a cytosolic precursor
instead and deliver it to the matrix, leaving the optional supply and
the loss with their owner. One chain becomes one active equivalent.
Presequence removal, folding and dimer formation are pooled into
arrival, and import machinery is assumed permissive.

Induced enzyme condenses matrix acetyl-CoA with acetoacetyl-CoA, so
HMG-CoA supply to HMGCL and acetoacetate release rise while thiolysis
and OXCT2 see less acetoacetyl-CoA. Compare a PPARA pulse during C4
oxidation at fixed HMGCL. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l03_hmgcs2 import active as enzyme
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixArrival(Component):
    source = (
        "Borrow the 1/T precursor arrival used for ALAS1 and ACADM. "
        "Assume permissive TOM and TIM capacity and no precursor loss."
    )
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    deliver = flow(source=precursor, target=mature, rate=arrival * precursor, publish_total=True)


precursor = cell.stock(cytosol, "hmgcs2_precursor", U)
engaged = cell.stock(cytosol, "hmgcs2_ribosomes", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("hmgcs2", ncoa1)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("l04_translate_hmgcs2"),
    MatrixArrival(precursor=precursor, mature=enzyme).named("l04_hmgcs2_matrix_arrival"),
)
start.update({precursor: 0 * U, engaged: 0 * U})
