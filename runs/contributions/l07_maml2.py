"""MAML2 connects released NICD1 to HES1 expression and feedback.

Q8IZL2 PMC135662 supports MAML2 coactivation of mammalian NOTCH1
on a HES1 reporter. Assume one productive ternary footprint and
exclusive template use with HES5 and PTOV1. Use the NOTCH3 route's
NICD1 import and disposal convention. PMID 12399594 supports HES1
negative autoregulation and fast protein loss. Assume one inhibitory
homodimer per effective site. No calibrated period or claim of cycling.

At fixed released domain vary MAML2 with MAML1 available. Track
NOTCH3 competition, HES1 translation and return of HES1 promoters
to repression. Include each ternary in NICD1, RBPJ and MAML2 totals.
Count the induced and self-repressed states in promoter balance,
two HES1 chains per dimer and no extra NICD1 generation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_hes5 as hes, l05_notch3 as n, transcription as tx, translation as tr
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MamlSwitch(Component):
    source = "Match MAML1 recruitment 1/(U² T) and 2 T lifetime until FBXW7 eligibility."
    domain: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=k * domain * factor * partner,
                 per_cycle=[spend(1, domain), spend(1, factor), spend(1, partner), form(1, assembled)])
    expire = cycle(rate=off * assembled,
                   per_cycle=[spend(1, assembled), form(1, eligible), form(1, factor), form(1, partner)])


class HesInduction(Component):
    source = "Assume twice basal weight only while ternary-bound. Borrow 1 T NOTCH3 export delay."
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=2 * ac.elongation.turnover * productive * ac.recruitable.of(bound, opened, closed)
                   / (actb + aldh2 + 1 * U), publish_total=True)
    export = flow(source=rna, target=message, rate=transit * rna)


class HesContact(BAF45Binding):
    source = "Assume 1/(U T) binding and 2 T residence for both contacts as at NOTCH3."


class HesPair(GmncDimer):
    source = "Assume rapid nuclear localization and the GMNC dimer exchange scale."


maml, assembled, bound, chain, pair, blocked = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "available_maml2", "nicd1_rbpj_maml2", "hes1_nicd1_rbpj_maml2", "free_hes1", "hes1_dimer", "hes1_feedback",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "hes1_message", "hes1_inactive", "hes1_ribosomes",
))
parts: tuple[Component, ...] = (
    MamlSwitch(domain=n.domain, factor=n.rbpj, partner=maml, assembled=assembled, eligible=n.eligible),
    HesContact(scaffold=hes.empty, partner=assembled, assembled=bound).named("hes1_maml2"),
    HesInduction(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                 actb=tx.actb_available, aldh2=tx.aldh2_available, rna=hes.rna, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("hes1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_hes1"),
    degradation(chain, 0.25 / T, source="Assume free HES1 mean lifetime matches 4 T RNA scale."),
    HesPair(chain=chain, pair=pair),
    HesContact(scaffold=hes.empty, partner=pair, assembled=blocked).named("hes1_self"),
    *(RemodelerAccess(pool=s).named(f"maml2_access_{i}") for i, s in enumerate((assembled, chain, pair))),
    # NICD1 recruitment here and NICD2 recruitment in l07_hes1_nicd2
    # both draw free MAML2, so its one policy sits here with the owner.
    RemodelerAccess(pool=maml).named("available_maml2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
