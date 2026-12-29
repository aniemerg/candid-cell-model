"""Compare incremental SUOX reduction at fixed intermembrane sulfite,
apo sites and molybdate with or without cytosolic MPT. Count MPT in
adenylate, cofactor and all newly loaded SUOX states. ATP adenine passes
through MPT-AMP to AMP. Do not assign matrix ETHE1 product to the IMS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_suox import reduced
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GephyrinMaturation(Component):
    source = (
        "Q9NQX3 RHEA:31331, PMIDs 26613940 and 27112598. Use the same "
        "bifunctional gephyrin amount for G-domain adenylation and "
        "E-domain Mo insertion with AMP release. Assume unsaturated "
        "domains with independent turnover at 1/T per active unit at "
        "unit substrates. Buffer water, protons and Mg."
    )
    enzyme: Stock = reads_amount(U)
    mpt: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    insertion = parameter(1 / (U * U * T), nonnegative=True)
    charge = cycle(rate=activation * enzyme * mpt * atp,
                   per_cycle=[move(1, mpt, intermediate), spend(1, atp), form(1, ppi)])
    insert = cycle(rate=insertion * enzyme * intermediate * metal,
                   per_cycle=[move(1, intermediate, cofactor), spend(1, metal), form(1, amp)],
                   publish_extent=True)


class SulfitePriming(Component):
    source = (
        "PMID 22854042 mammalian mitochondrial maturation. Lump MoCo "
        "delivery, insertion and completion of heme loading into one step "
        "per imported SUOX site, assuming sufficient heme. PMC2841525 "
        "supports sulfite oxidation reducing Mo(VI) to Mo(IV). Borrow "
        "SUOX unit nitrite turnover scale for both encounters. No return "
        "from Mo(V) or continuous electron supply assumed."
    )
    cofactor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    sulfite: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=loading * apo * cofactor,
                 per_cycle=[move(1, apo, oxidized), spend(1, cofactor)])
    reduce = cycle(rate=activity * oxidized * sulfite,
                   per_cycle=[move(1, oxidized, reduced), move(1, sulfite, sulfate)], publish_extent=True)


active, mpt, intermediate, metal, cofactor = (
    cell.stock(cytosol, name, U) for name in (
        "active_gephyrin", "molybdopterin", "mpt_amp", "molybdate", "moco",
    )
)
apo, oxidized, sulfite, sulfate = (
    cell.stock(matrix, "ims_" + name, U) for name in ("apo_suox", "suox_mo_vi", "sulfite", "sulfate")
)
parts: tuple[Component, ...] = (
    GephyrinMaturation(enzyme=active, mpt=mpt, atp=atp_c, intermediate=intermediate,
                       ppi=ppi, metal=metal, cofactor=cofactor, amp=amp),
    SulfitePriming(cofactor=cofactor, apo=apo, oxidized=oxidized, reduced=reduced,
                   sulfite=sulfite, sulfate=sulfate),
    synthesis(active, 0.05 * U / T, source="Assume balanced renewal of one catalytic unit."),
    degradation(active, 0.05 / T, source="Assume a 20 T mean active lifetime."),
    # Owner policy: l08_arhgef9 also draws gephyrin into submembrane clusters.
    Access(pool=active).named("gephyrin_active_access"),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, mpt: 0 * U, intermediate: 0 * U, metal: 0 * U, cofactor: 0 * U,
    apo: 0 * U, oxidized: 0 * U, sulfite: 0 * U, sulfate: 0 * U,
}
