"""Q9UJM8, RHEA:25311, R-HSA-389842. In a hepatic pulse compare
glycine release and catalase substrate across active HAO1 pools at
fixed glycolate and alanine. Each C2 substrate becomes one C2
glyoxylate. One oxygen molecule accepts two electrons to become
one peroxide. Retain bound FMN and count active site equivalents.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome, oxygen, peroxide
from runs.contributions.l12_agxt import glyoxylate
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycolateOxidation(Component):
    source = (
        "PMID 10777549 and 18215067: apparent glycolate Km 120 and "
        "141 micromolar at pH 7.5 with DCIP, latter at 37 C. Assume "
        "100 micromolar/U local glycolate, using 1.41 U only as a "
        "sensitivity midpoint. Oxygen is the physiological acceptor "
        "(PMC2781520). Product of saturations, oxygen half-response "
        "1 U and turnover 1/T are illustrative, not oxygen assay fits."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    half = parameter(1.41 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * enzyme * substrate / (half + substrate) * oxygen / (1 * U + oxygen),
        per_cycle=[move(1, substrate, product), move(1, oxygen, peroxide)], publish_extent=True,
    )


active = cell.stock(peroxisome, "active_hao1", U)
glycolate = cell.stock(peroxisome, "glycolate", U)
# HAO1 forms a 4-chain enzyme. Mature HAO1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hao1_assembly = homomer(
    "HAO1", peroxisome, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.025 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9UJM8 (HAO1), RHEA:16789. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    GlycolateOxidation(enzyme=active, substrate=glycolate, product=glyoxylate,
                       oxygen=oxygen, peroxide=peroxide),
    synthesis(hao1_assembly.chain, 0.05 * U / T, source="Balance at unit FMN-loaded site abundance."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime, no hepatocyte hours to T mapping."),
)
start: dict[Stock, Quantity] = {active: 1 * U, glycolate: 0 * U}
parts = (*parts, *hao1_assembly.parts)
start.update(hao1_assembly.start)
