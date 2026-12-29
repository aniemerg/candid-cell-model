"""P20061. PMID 23846701 supports tight human haptocorrin binding.
PMID 22556 found transfer to intrinsic factor within ten minutes
after pancreatic proteolysis in vitro. Represent a post-gastric
luminal aliquot offered to the existing apical uptake model. Ignore
intestinal transit delay. Keep host protein secretion outside the
cell. No intracellular TCN1 production or direct matrix delivery.

At fixed total B12 and IF vary luminal protease availability. Compare
Cubam pit recruitment and lysosomal ABCD4 delivery. Count one vitamin
per loaded TCN1, IF or Cubam cargo. Fragments retain one TCN1
equivalent per cleavage and cannot recapture vitamin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cblif import offered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalCobalamin(Component):
    source = (
        "Assume effectively irreversible 1:1 capture on the pulse scale, "
        "twice l11_cblif encounter propensity. At unit effective pancreatic "
        "protease use 1 T cleavage of free and loaded protein, releasing "
        "B12 for IF. No conversion of assay minutes to T. Buffer water."
    )
    carrier: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * carrier * vitamin,
                 per_cycle=[move(1, carrier, loaded), spend(1, vitamin)], publish_extent=True)
    clear = cycle(rate=cleavage * carrier * protease, per_cycle=[move(1, carrier, fragments)])
    release = cycle(rate=cleavage * loaded * protease,
                    per_cycle=[move(1, loaded, fragments), form(1, vitamin)], publish_extent=True)


carrier, loaded, fragments, protease = states = tuple(
    cell.stock(cytosol, "apical_lumen_" + name, U) for name in (
        "tcn1", "tcn1_b12", "tcn1_fragments", "pancreatic_tcn1_protease_sites",
    )
)
parts: tuple[Component, ...] = (
    LuminalCobalamin(carrier=carrier, vitamin=offered, loaded=loaded,
                     fragments=fragments, protease=protease),
    Access(pool=offered).named("luminal_b12_access"),
    synthesis(protease, 0 * U / T, source="Optional luminal protease arrival."),
    degradation(protease, 0.1 / T, source="Assume 10 T mean active luminal lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
