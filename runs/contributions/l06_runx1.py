"""Compare RUNX1 starts under finite AGO2 with and without VAPA.
Count each message once across the five occupied states and the free
template. Existing commitments still complete. No cleavage inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_vapa as risc, l06_mir132 as guide_loading, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SharedTarget(risc.PseudogeneCapture):
    source = (
        "Reactome 99 R-HSA-8935785, Fontana et al. 2007. Select "
        "miR-20a and miR-106a within existing family inputs plus miR-17. "
        "Assume one repressive footprint per message, reversible capture "
        "of preloaded AGO2:guide:TNRC6C and no initiation while bound. "
        "Match VAPA unit-input rates and 1 T residence. Exclude guides "
        "linked to RNA loss from this noncleaving branch."
    )


class AdditionalTarget(guide_loading.Mecp2Target):
    source = (
        "R-HSA-8935785, PMID 19114653 and Browne et al. 2016. "
        "Represent miR-27a and miR-378a as additional optional guides "
        "using the miR-132 1 T binding model and 0.25/T guide loss. "
        "No assumption that the two contexts normally coincide."
    )


message, engaged, product = (
    cell.stock(cytosol, name, U) for name in ("runx1_mrna", "runx1_ribosomes", "new_runx1")
)
translate = tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("translate_runx1")
parts: tuple[Component, ...] = (translate, Access(pool=message).named("runx1_message_access"))
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, product: 0 * U}
bound = {}
for name, pool in (("mir17", risc.ready17), ("mir20a", risc.ready20), ("mir106a", risc.ready),
                   ("mir27a", None), ("mir378a", None)):
    bound[name] = cell.stock(cytosol, "runx1_ago2_tnrc6c_" + name, U)
    start[bound[name]] = 0 * U
    if pool is not None:
        parts += (SharedTarget(loaded=pool, target=message, held=bound[name]).named("runx1_" + name),)
    else:
        guide = cell.stock(cytosol, name + "_guide", U)
        loaded = cell.stock(cytosol, "ago2_" + name, U)
        start.update({guide: 0 * U, loaded: 0 * U})
        parts += (
            AdditionalTarget(guide=guide, ago2=risc.ago2, loaded=loaded, effector=risc.scaffold,
                             message=message, bound=bound[name]).named("runx1_" + name),
            Access(pool=loaded).named(name + "_loaded_access"),
        )
