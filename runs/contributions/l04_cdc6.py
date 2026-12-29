"""Follow an E2F-responsive CDC6 cohort into the shared translation pool.

CPX-7728 title and roster identify RB1/E2F3/DP1 with unresolved counts.
The description mixes E2F paralogs. Use the existing l07_e2f masking
hypothesis. Human T98G promoter ChIP (PMC2838078 Fig 2) motivates CDC6
as a target of activating E2Fs. Direct E2F3 masking by RB1 here is an
assumption, distinct from the E2F4/p130 repression observed in quiescence.

Q14140, PMID 19152710 reports higher CDC6 expression with TRIP-Br2
in fibroblasts. Borrow only the sign for an optional human G1 pulse.
Assume rapidly exchanging nuclear coactivator, without requiring a
specific E2F3 contact. Compare equal active sites with and without
SERTAD2. Half of an assumed 50% maximum gain at 1 U, matching
the site pool. E2F6 allocation still acts on the whole output.

Allocate a basal 0.01 U of background Pol II weight, like MNT. Count only
the induced cohort. Assume common RNA export, shortening and translation
scales with processing folded into arrival. Track CDC6 before localization,
with an assumed 10 T lifetime. No cell-cycle state transition is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_e2f as e, transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CDC6Induction(Component):
    source = "CPX-7728. Only unmasked E2F contributes to induced transcription."
    active: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    gain = parameter(0.5, nonnegative=True)
    weight = parameter(0.01 * U, nonnegative=True)
    # A 1 U effective competing site pool keeps the response finite without E2F sites.
    induce = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * weight / (actb + aldh2 + 1 * U)
        * active / (active + masked + vacant + 1 * U)
        * (1 + gain * coactivator / (1 * U + coactivator)),
        publish_total=True,
    )


sertad2 = cell.stock(nucleus, "available_sertad2", U)
message = cell.stock(cytosol, "cdc6_mrna", U)
inactive = cell.stock(cytosol, "inactive_cdc6_mrna", U)
engaged = cell.stock(cytosol, "cdc6_ribosomes", U)
product = cell.stock(cytosol, "cdc6_new", U)
induction = CDC6Induction(
    coactivator=sertad2, active=e.active, masked=e.masked, vacant=e.sites, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, message=message,
)
parts: tuple[Component, ...] = (
    induction,
    tr.MessageDecay(message=message, inactive=inactive).named("cdc6_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("cdc6_translation"),
    degradation(product, 0.1 / T, source="Synthetic CDC6 loss before localization."),
)
start: dict[Stock, Quantity] = {sertad2: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, product: 0 * U}

