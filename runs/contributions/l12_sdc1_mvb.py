"""PMID 22660413. Endosomal syndecan-syntenin-ALIX supports ILV
budding. Test an SDC1 tail cohort starting on the same surface as
collagen contacts. Assume HS competence, permissive ESCRT and one
release equivalent per loaded cohort as in l08_vamp5.

Compare zero and positive ALIX with syntenin and Rab27B available.
Follow collagen occupancy and VAMP5 release. For a pulse with no other
MVB input, count SDC1 tails across surface, matrix contacts, internal
receptor, adapted, packaged, peripheral and released cargo. Count one
syntenin and ALIX each in every packaged or downstream unit. No
inference on intact ectodomain export or physical particle number.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l02_sdc1 import surface
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab27b import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailBinding(BAF45Binding):
    source = "Assume one syntenin binding unit per tail, 1/(U T) association and 2 T residence."


class Sorting(Component):
    source = (
        "Assume unoccupied surface receptors sample endosomes and return "
        "at equal 0.5/T. Lump ALIX recruitment and budding at 1/(U T). "
        "Follow co-packaged fraction only, with no protein replenishment."
    )
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    adapted: Stock = reads_amount(U)
    alix: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    sampling = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    uptake = flow(source=outer, target=inner, rate=sampling * outer)
    recycle = flow(source=inner, target=outer, rate=sampling * inner)
    bud = cycle(rate=capture * adapted * alix, publish_extent=True,
                per_cycle=[move(1, adapted, cargo), spend(1, alix)])


inner, adapted, syntenin, alix = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("endosomal_sdc1", "sdc1_syntenin_complex", "syntenin1", "pdcd6ip")
)
parts: tuple[Component, ...] = (
    Access(pool=inner).named("endosomal_sdc1_access"),
    Access(pool=adapted).named("adapted_sdc1_access"),
    TailBinding(scaffold=inner, partner=syntenin, assembled=adapted).named("sdc1_mvb_tailbinding"),
    Sorting(outer=surface, inner=inner, adapted=adapted, alix=alix, cargo=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
