"""CDK5-primed PER2 recruits CRY1 into a nuclear pair.

R-HSA-9920673 maps mouse S394 to human S396. PMID 31687929 supports
facilitated association and nuclear entry in mouse. Select the same
PER2/CRY1 dominated pulse as l07_cry_per in a p35-positive context.
p35 activates the existing cytosolic CDK5. Select entry without
resolving CK1 passengers, distinct from CK1epsilon-mediated transport.
No inferred requirement for phosphorylation of all PER isoforms.

Compare 0 and 0.25 U p35-CDK5 at fixed preformed CLOCK-BMAL1.
Follow alternative CK1 loading, nuclear CRY delivery and SIRT1 output.
One ATP becomes ADP per priming. Each pair holds one of each family.
Assume phosphate removal during nuclear dissociation with effective
phosphatase and water buffered. Return PER to the exchangeable family
and CRY to the existing nuclear pool. No new CRY or PER production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_dcx import kinase
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_clock import per, cry
from runs.contributions.l07_cry_per import cargo
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PerPriming(CadherinTailTransfer):
    source = "PMID 31687929. Borrow CLOCK priming 1/(U T) and 1 U ATP midpoint."


class EnhancedPair(NucleosomeContact):
    source = "PMID 31687929. Assume twice the basal encounter and unchanged 2 T dwell."


class PairEntry(Component):
    source = "Borrow 1 T cargo transit and equilibration from l07_cry_per. Transport work implicit."
    pair: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    per: Stock = reads_amount(U)
    cry: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    transport = flow(source=pair, target=imported, rate=entry * pair, publish_total=True)
    release = cycle(rate=reset * imported, per_cycle=[
        spend(1, imported), form(1, per), form(1, cry), form(1, pi),
    ], publish_extent=True)


marked = cell.stock(cytosol, "per2_s396p", U)
pair = cell.stock(cytosol, "per2_s396p_cry1", U)
imported = cell.stock(nucleus, "per2_s396p_cry1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, pair, imported)}
parts: tuple[Component, ...] = (
    PerPriming(kinase=kinase, before=per, after=marked, atp=atp_c, adp=adp_c),
    EnhancedPair(reader=cry, free=marked, bound=pair, association=2 / (U * T)),
    PairEntry(pair=pair, imported=imported, per=per, cry=cargo, pi=phosphate_c),
    RemodelerAccess(pool=marked).named("per2_s396p_access"),
    RemodelerAccess(pool=pair).named("per2_s396p_cry_access"),
    degradation(marked, 0.25 / T, source="Match unbound PER 4 T lifetime, phosphate in fragments."),
)
