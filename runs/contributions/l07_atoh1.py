"""Q92858. HES1-sensitive initiation of an ATOH1 feedback loop.

PMID 26932672, mouse cochlear promoter and enhancer studies. Apply to
an optional human sensory precursor. PMID 17961150 supports ATOH1/E47
DNA binding on a separate hair cell target. Assume that pair supplies
the autoregulatory enhancer here. Pool enhancer and promoter into one
effective exclusive regulatory unit, without literal site overlap.

At fixed E47 vary Notch-induced HES1. Count sites across permissive,
repressed and activated states. Activated sites replace basal output
rather than adding a second basal flux. One E47 is retained per free
or DNA-bound activator, changing E47 access for ID1 and CDH1. No
inference about final cell fate.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l07_e47 import chain as e47
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_maml2 import pair as hes
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class AtohContact(BAF45Binding):
    source = "Borrow HES1 feedback binding 1/(U T) and 2 T dwell for all three contacts."


class AtohResponse(Component):
    source = "Assume half weight at baseline, full at activation with rapid processing and export."
    pol: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    basal = parameter(0.5, within=(0, 1))
    produce = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * pol * (basal * site + active) / (actb + aldh2 + 1 * U),
                   publish_total=True)


chain, pair, site, silent, active = nuclear = tuple(cell.stock(nucleus, "atoh1_" + key, U)
    for key in ("free", "e47", "promoter", "hes1", "feedback"))
message, busy, inactive = cyt = tuple(cell.stock(cytosol, "atoh1_" + key, U)
                                      for key in ("message", "ribosomes", "inactive"))
parts: tuple[Component, ...] = (
    AtohContact(scaffold=chain, partner=e47, assembled=pair).named("atoh1_e47_pair"),
    AtohContact(scaffold=site, partner=hes, assembled=silent).named("atoh1_hes1"),
    AtohContact(scaffold=site, partner=pair, assembled=active).named("atoh1_auto"),
    AtohResponse(pol=ac.productive, site=site, active=active, actb=tx.actb_available,
                 aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("atoh1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_atoh1"),
    degradation(chain, 0.25 / T, source="Assume HES1-like 4 T free lifetime and rapid nuclear import."),
    *(RemodelerAccess(pool=s).named(f"atoh1_access_{i}") for i, s in enumerate((chain, pair, site))),
)
# Assign 0.001 U of residual promoter weight only in the sensory scenario.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
