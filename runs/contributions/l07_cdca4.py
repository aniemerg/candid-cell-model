"""Q9BXL8. Negative feedback from CDCA4 to the shared E2F cohort.

PMID 16984923, human promoter and transcription assays, supports
E2F induction of CDCA4 and reduced E2F-dependent activation. Select
E2F3-DP1 and assume one CDCA4 silences an active promoter until
release. This is an effective complex, not proof of direct binding
to E2F3 or an obligatory endogenous effect on CDC6.

At fixed E2F3 input compare zero and 0.001 U CDCA4 locus weight.
Track CDC6 RNA and TIP60 recruitment after CDCA4 translation. Each
suppressed site retains one E2F3-DP1 and CDCA4 but no RB1. Include
it in the E2F6-adjusted CDC6 denominator. Free protein alone retires.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l07_e2f import active
from runs.contributions.l07_e2f6 import suppressed
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CdcaResponse(Component):
    source = "Assume 1 U E2F activity midpoint, rapid RNA export and protein import."
    active: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    weight = parameter(0 * U, nonnegative=True)
    output = flow(source=external("implicit_nucleotides"), target=message,
                  rate=ac.elongation.turnover * productive * weight * active
                  / (1 * U + active) / (1 * U + actb + aldh2), publish_total=True)


class CdcaMask(BAF45Binding):
    source = "Borrow RB1 1/(U T) masking and 2 T residence."


free = cell.stock(nucleus, "free_cdca4", U)
message, busy, inactive = states = tuple(cell.stock(cytosol, "cdca4_" + key, U)
                                        for key in ("message", "ribosomes", "inactive"))
parts: tuple[Component, ...] = (
    CdcaResponse(active=active, productive=ac.productive, actb=tx.actb_available,
                 aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("cdca4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=free).named("translate_cdca4"),
    degradation(free, 0.1 / T, source="Borrow CDC6 free lifetime of 10 T."),
    RemodelerAccess(pool=free).named("free_cdca4_access"),
    CdcaMask(scaffold=active, partner=free, assembled=suppressed),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, free)}
