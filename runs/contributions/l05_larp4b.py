"""Q92615. Human cell PAR-CLIP and CKB 3' UTR binding in vitro
(PMID 26001795, Fig 3) support protection. Assume 1:1 occupancy
prevents shortening, with 1/T binding at unit partner and 2 T
residence. Free and bound templates have equal initiation rates.
Charge every start to shared ribosomes. Two translated B chains
form one active BB dimer (NCBI Gene 1152), at assumed 1/(U T).
l10_creatine retains active loss and phosphocreatine exchange.

Set fraction to one with a CKB template pulse to replace implicit
supply entirely. Compare at matched initial active enzyme and mRNA.
Default zero preserves original replenishment without new starts.
Count bound template with free and inactive forms, LARP4B is reused.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l10_creatine as ck, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis


class TemplateProtection(Component):
    source = __doc__
    implicit: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    fraction = parameter(0, within=(0, 1))
    replace_supply = control(target=implicit, replace=implicit.baseline * (1 - fraction))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(message, capacity=ceiling * message, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * message * factor,
                 per_cycle=[spend(1, message), spend(1, factor), form(1, protected)])
    leave = cycle(rate=release * protected,
                  per_cycle=[spend(1, protected), form(1, message), form(1, factor)])
    start_chain = flow(source=free, target=engaged,
                       rate=fraction * loading * free * (message + protected), publish_total=True)
    assemble = cycle(rate=pairing * chain * chain,
                     per_cycle=[spend(2, chain), form(1, active)], publish_extent=True)


message, factor, protected, inactive, engaged, chain = (
    cell.stock(cytosol, name, U) for name in (
        "ckb_mrna", "free_larp4b", "larp4b_ckb_mrna", "inactive_ckb_mrna", "ckb_ribosomes", "ckb_chain",
    )
)
supply = next(p for p in ck.parts if isinstance(p, Synthesis) and p.protein is ck.ckb)
route = TemplateProtection(implicit=supply.produce, message=message, factor=factor, protected=protected,
                           free=tr.free, engaged=engaged, chain=chain, active=ck.ckb)
parts: tuple[Component, ...] = (
    route, tr.MessageDecay(message=message, inactive=inactive).named("ckb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain,
                   loading=0 / (U * T)).named("ckb_completion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, factor, protected, inactive, engaged, chain)}
