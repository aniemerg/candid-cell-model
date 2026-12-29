"""R-HSA-1667005. Do perlecan fragments feed lysosomal HS salvage?

Select the HSPG2 option and one accessible domain-I chain on the
existing FGF2-free MMP3 fragment set. Assume bulk endocytosis and
acidic delivery. PMID 26575439 supports internal beta-glucuronide
hydrolysis by mature HPSE. Keep the core and proximal stub together.
Track distal fragments whose preexisting nonreducing end is GlcNS
without 6-O sulfate. Assume accessibility to SGSH after release,
not production of that distal terminus by the internal cut.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_perlecan_fgf2 import fragments
from runs.contributions.l09_sgsh import sulfated
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalPerlecan(Component):
    source = (
        "Borrow SULF1 2 T bulk transit and surface HPSE unit "
        "encounter. Assume 1 T hydrolysis after commitment to a "
        "mature 8/50 kDa heterodimer. Buffer water."
    )
    external: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    uptake = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    enter = flow(source=external, target=inside, rate=uptake * external)
    dock = cycle(rate=capture * inside * enzyme,
                 per_cycle=[spend(1, enzyme), move(1, inside, occupied)])
    cut = cycle(rate=cleavage * occupied, per_cycle=[
        move(1, occupied, stub), form(1, enzyme), form(1, distal),
    ], publish_extent=True)


inside, active, held, stub = states = tuple(cell.stock(lysosome, name, U) for name in (
    "mmp3_perlecan_fragments", "mature_hpse", "hpse_perlecan", "perlecan_hs_stub_sets",
))
parts: tuple[Component, ...] = (
    Access(pool=active).named("lysosomal_hpse_access"),
    LysosomalPerlecan(external=fragments, inside=inside, enzyme=active, occupied=held,
                      stub=stub, distal=sulfated),
    synthesis(active, 0 * U / T, source="Optional mature lysosomal delivery distinct from surface HPSE."),
    degradation(active, 0.1 / T, source="Match SGSH 10 T active lifetime."),
)
# Compare SGSH sulfate release and HGSNAT acetyl-CoA use across
# HPSE inputs at equal MMP3. Include inside, held and stub in the
# perlecan balance. Each stub corresponds to one distal chain released.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
