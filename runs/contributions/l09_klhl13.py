"""Post-envelope-breakdown Aurora B on mitotic chromosomes.

R03 CPX-8090 Description and inferred 2:2:2 roster. Human mitotic cells
(PMID 17543862) implicate both KLHL9 and KLHL13 in Aurora B removal.
Treat one KLHL13 adaptor set as competent with KLHL9 available in excess.
Do not infer activity of the isolated homodimer. Borrow the shared CRL3
assembly and tagging scales without inferring measured affinities.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l09_spop as crl3
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PassengerRelocation(Component):
    source = (
        "PMID 17543862 reports central spindle accumulation. Model the "
        "nonproteolytic fraction only. Collapse removal and capture into "
        "1 T transit at anaphase, keeping the tag with the redistributed "
        "cohort until its unresolved processing. No Aurora B fragments."
    )
    tagged: Stock = reads_amount(U)
    relocated: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    move = flow(source=tagged, target=relocated, rate=transit * tagged, publish_total=True)


adaptor = cell.stock(cytosol, "available_klhl13_sets", U)
active = cell.stock(cytosol, "active_crl3_klhl13", U)
chromosomal = cell.stock(cytosol, "mitotic_chromosome_aurkb", U)
tagged = cell.stock(cytosol, "tagged_chromosome_aurkb", U)
spindle = cell.stock(cytosol, "tagged_spindle_aurkb", U)
assembly = crl3.Assembly(core=crl3.core_c, adaptor=adaptor, active=active).named("assemble_klhl13")
tagging = crl3.Tagging(
    ligase=active, donor=donor, client=chromosomal, tagged=tagged,
).named("tag_aurkb")
relocation = PassengerRelocation(tagged=tagged, relocated=spindle)
parts: tuple[Component, ...] = (
    assembly, tagging, relocation,
    synthesis(adaptor, 0 * U / T, source="Pre-existing adaptor pulse only."),
    degradation(active, 0.1 / T, source="Borrow assembled CRL3 lifetime of 10 T."),
)
# Add an adaptor pulse to track redistribution at fixed total kinase.
start: dict[Stock, Quantity] = {
    adaptor: 0 * U, active: 0 * U, chromosomal: 1 * U, tagged: 0 * U, spindle: 0 * U,
}
