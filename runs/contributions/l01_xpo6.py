"""Q96QU8 PMID 14592989. Replace an equal part of a cytosolic ACTB
pulse with nuclear mature monomer. Compare XPOT export and filament
assembly as PFN1 varies. Both loaded states contain one XPO6, one
Ran-GTP and one profilin-actin pair. Dissociate after delivery before
entry to bulk monomer. Keep actin nucleotide state implicit as there.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l08_ranbp1 import bp, pair
from runs.contributions.l08_xpo4 import RanCargoExport
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell, nucleus


class NuclearProfilin(SkaPairing):
    source = "PMC275422. Assume PFN1:ACTB pairing 1/(U T) and 0.5/T escape before export."


class ActinExport(RanCargoExport):
    source = (
        "PMID 14592989 exportin 6 specificity for profilin-actin. "
        "Borrow XPO4 Ran recruitment, 1 T reference pore transit and "
        "RANBP1 handoff with rapid receptor return."
    )


class ProfilinRelease(Component):
    source = "Assume first cytosolic dissociation at 0.5/T as in nucleus. Stop before PFN1 return."
    cargo: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    release = cycle(rate=off * cargo, per_cycle=[move(1, cargo, actin), form(1, profilin)],
                    publish_extent=True)


pfn, actin, cargo, receptor, loaded = (cell.stock(nucleus, name, U) for name in
    ("free_pfn1", "mature_actb", "pfn1_actb", "xpo6", "xpo6_ran_gtp_pfn1_actb"))
arrived, delivered, free = (cell.stock(cytosol, name, U) for name in
    ("arrived_xpo6_ran_gtp_pfn1_actb", "exported_pfn1_actb", "free_pfn1"))
parts: tuple[Component, ...] = (
    NuclearProfilin(first=pfn, second=actin, pair=cargo),
    Access(pool=cargo).named("nuclear_pfn1_actb_access"),
    ActinExport(cargo=cargo, receptor=receptor, ran=ran_gtp, loaded=loaded, pore=resident,
                primed=primed, arrived=arrived, bp=bp, pair=pair, delivered=delivered),
    ProfilinRelease(cargo=delivered, profilin=free, actin=actb_protein),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pfn, actin, cargo, receptor, loaded, arrived, delivered, free)
}
