"""Reactome R-HSA-5626223. An immature mother centriole cohort.

PMID 24469809 links C2CD3 to distal appendage assembly. Track only
centriolar OFD1, excluding the satellite pool of PMID 24089205.
PMID 23348840 supports CEP83 upstream of CEP89 and SCLT1, with CEP164
and FBF1 dependent on SCLT1 independently of CEP89. Count a complete
set before membrane capture (CEP164 docking, PMID 23253480).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_cep83 as dock
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AppendageMaturation(Component):
    source = (
        "C2CD3 marks supplied immature sites distinct from already competent "
        "empty_appendage_sites. Assume stable OFD1 incorporation, without "
        "direct binding inference. One functional equivalent per site. "
        "Borrow 1 T reference encounters from l11_cep83. Pool the two "
        "SCLT1-dependent captures. Charge the independent CEP89 arm only "
        "at completion, without specifying its actual arrival order."
    )
    immature: Stock = reads_amount(U)
    ofd1: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cep83: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sclt1: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    fbf1: Stock = reads_amount(U)
    cep164: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    cep89: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cep83, capacity=ceiling * cep83, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    distal = parameter(1 / (U * U * T), nonnegative=True)
    license = cycle(rate=encounter * immature * ofd1,
                    per_cycle=[move(1, immature, ready), spend(1, ofd1)])
    seed = cycle(rate=encounter * ready * cep83,
                 per_cycle=[move(1, ready, base), spend(1, cep83)])
    extend = cycle(rate=encounter * base * sclt1,
                   per_cycle=[move(1, base, platform), spend(1, sclt1)])
    recruit = cycle(rate=distal * platform * fbf1 * cep164,
                    per_cycle=[move(1, platform, outer), spend(1, fbf1), spend(1, cep164)])
    finish = cycle(rate=encounter * outer * cep89,
                   per_cycle=[move(1, outer, complete), spend(1, cep89)], publish_extent=True)


immature, ofd1, ready, base, sclt1, platform, fbf1, cep164, outer, cep89 = (
    cell.stock(cytosol, name, U) for name in (
        "c2cd3_mother_sites", "centriole_accessible_ofd1", "c2cd3_ofd1_sites",
        "c2cd3_cep83_base", "available_sclt1", "c2cd3_sclt1_platform",
        "available_fbf1", "available_cep164", "c2cd3_outer_appendage", "available_cep89",
    )
)
route = AppendageMaturation(immature=immature, ofd1=ofd1, ready=ready, cep83=dock.cep83,
                            base=base, sclt1=sclt1, platform=platform, fbf1=fbf1,
                            cep164=cep164, outer=outer, cep89=cep89, complete=dock.assembled)
parts: tuple[Component, ...] = (route,)
# Compare docking and CPLANE loading at different OFD1 inputs with only
# immature sites supplied. Count C2CD3 through assembled and docked states.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (immature, ofd1, ready, base, sclt1, platform, fbf1, cep164, outer, cep89)
}
