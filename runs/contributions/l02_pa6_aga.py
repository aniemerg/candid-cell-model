"""MAR07574. Correct the product to free aspartate (P20933
RHEA:11544). Follow lysosomal PA6-Asn after removal of flanking
peptide. PMID 3149519 supports reducing-end order in rat liver
lysosomes. Apply to accessible human core fucose before AGA and
retain both sialylated antennae during this short pulse. No direct
transfer from secreted or Golgi stocks is assumed.

Compare FUCA1 available for glycolipid turnover and ammonium
transport at matched PA6-Asn with varied AGA. Include held in
both PA6 and FUCA1. One fucose, one aspartate and one ammonium
are released sequentially per chain. The free glycan retains the
reducing chitobiose for subsequent trimming. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_aga as aga
from runs.contributions.l02_core_fucose import active, lumen
from runs.nuclear_inventory import cell


class Pa6Defucosylation(Component):
    source = "Borrow core FUCA1 encounter and 1 T processing scales, sharing its existing allocation."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    fucose: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * substrate * enzyme, per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    cut = cycle(rate=turnover * held, per_cycle=[move(1, held, residual), form(1, enzyme), form(1, fucose)],
                publish_extent=True)


substrate, held, residual, intermediate, glycan = states = tuple(
    cell.stock(aga.lysosome, name, U) for name in (
        "pa6_asn", "fuca1_pa6_asn", "defucosylated_pa6_asn",
        "defucosylated_pa6_glycosylamine", "defucosylated_pa6_free",
    )
)
parts: tuple[Component, ...] = (
    Pa6Defucosylation(enzyme=active, substrate=substrate, held=held, residual=residual, fucose=lumen),
    aga.GlycoasparagineCleavage(enzyme=aga.active, substrate=residual, intermediate=intermediate,
                                aspartate=aga.asp, sugar=glycan, ammonium=aga.trapped).named("pa6_aga"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
