"""Q8N5Z0 rows 543054, 543059 (IDA). Human KAT II accepts multiple
oxo acids in vitro (https://pmc.ncbi.nlm.nih.gov/articles/PMC2559858/).
Resolve only two present here. Assume rapid cyclization to kynurenate
after transfer, buffered water and stable PLP occupancy. Carbon from
the C5 or C2 acceptor stays in glutamate or glycine respectively.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_hoga1 import glyoxylate
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KynurenineTransfer(Component):
    source = (
        "Q8N5Z0. Dilute substrates, assumed equal effective activities to "
        "isolate acceptor availability. Borrow GPT2 scale. Matrix 2-OG "
        "allocation is shared with GPT2 and AASS."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    kg: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    glyox: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    kg_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    glyox_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # AADAT Q8N5Z0, human apparent Km 4.7 mM for kynurenine, PMID 18620547.
    # Assume 100 micromolar per U for kynurenine. Retain the original low-substrate slope.
    apparent_aadat_donor = parameter(47 * U, within=(1e-8, 100000))
    # AADAT Q8N5Z0, human apparent Km 1.2 mM for 2-oxoglutarate, PMID 18620547.
    # Assume 100 micromolar per U for alpha_ketoglutarate. Retain the original low-substrate slope.
    apparent_aadat_kg = parameter(12 * U, within=(1e-8, 100000))
    via_kg = cycle(rate=(kg_rate * enzyme * donor * kg)
                 * apparent_aadat_donor / (apparent_aadat_donor + donor)
                 * apparent_aadat_kg / (apparent_aadat_kg + kg),
                   per_cycle=[spend(1, donor), spend(1, kg), form(1, product), form(1, glu)],
                   publish_extent=True)
    via_glyox = cycle(rate=(glyox_rate * enzyme * donor * glyox)
                 * apparent_aadat_donor / (apparent_aadat_donor + donor),
                      per_cycle=[spend(1, donor), spend(1, glyox), form(1, product), form(1, gly)],
                      publish_extent=True)


active = cell.stock(matrix, "active_aadat", U)
kynurenine = cell.stock(matrix, "kynurenine", U)
kynurenate = cell.stock(matrix, "kynurenate", U)
glycine = cell.stock(matrix, "glycine", U)
transfer = KynurenineTransfer(enzyme=active, donor=kynurenine, product=kynurenate,
                              kg=alpha_ketoglutarate, glu=glutamate, glyox=glyoxylate, gly=glycine)
# AADAT forms a 2-chain enzyme. Mature AADAT counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aadat_assembly = homomer(
    "AADAT", matrix, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q8N5Z0 (AADAT), RHEA:14089. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(aadat_assembly.chain, 0.05 * U / T, source="Assume balanced import and PLP loading.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative GPT2 lifetime of 20 T.")
parts: tuple[Component, ...] = (transfer, supply, loss)
# Match the HOGA1 input pulse. Supply isocitrate for the competing IDH3 route.
start: dict[Stock, Quantity] = {active: 1 * U, kynurenine: 0.1 * U, kynurenate: 0 * U, glycine: 0 * U}


# AADAT delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "AADAT", aadat_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *aadat_assembly.parts)
start.update(aadat_assembly.start)
