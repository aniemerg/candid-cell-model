"""Compare PTEN completion and free ribosome use at fixed total RNA
and varying miR-137. Only miR-137 occupancy gates initiation in this
comparison. Other guides retain their original binding-only interpretation.
"""
from cellmodel import Component, Quantity, Stock, U, flow, reads_amount
from runs.contributions import l06_vapa as targets, l06_mir132 as risc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Mir137Capture(risc.Mecp2Target):
    source = (
        "Reactome 99 R-HSA-9615571, PMIDs 26843422 and 28683304. "
        "Assume reversible initiation exclusion with continued completion "
        "of existing chains. Borrow miR-132 1 T unit-input target "
        "capture and release, 0.25/T guide turnover. No slicing or "
        "additional PTEN regulation inferred. Hold new protein for this pulse."
    )


guide, loaded, held, engaged, protein = (
    cell.stock(cytosol, name, U) for name in (
        "mir137_guide", "ago2_mir137", "pten_ago2_mir137_tnrc6c", "pten_ribosomes", "new_pten",
    )
)
route = Mir137Capture(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                      message=targets.pten_message, bound=held)
translate = tr.Translation(message=targets.pten_message, free=tr.free, engaged=engaged,
                           product=protein).named("translate_pten")


class BoundStart(Component):
    source = "Match free PTEN initiation for guides modeled only for binding."
    template: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    initiate = flow(source=free, target=engaged, rate=translate.loading * template * free)


other = (
    targets.bound21, targets.pten106, targets.pten17, targets.pten19,
    targets.pten19b, targets.pten20, targets.pten26,
    *(cohort[3] for cohort in targets.pten_cohorts.values()),
)
parts: tuple[Component, ...] = (
    route, translate, Access(pool=loaded).named("mir137_loaded_access"),
    *(BoundStart(template=template, free=tr.free, engaged=engaged).named("start_" + template.key.replace(".", "_"))
      for template in other),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, held, engaged, protein)}
