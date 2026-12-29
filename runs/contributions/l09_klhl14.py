"""One optional ER cohort competing for exit and clearance.

CPX-8091 inferred 2:2:2 assembly. PMID 32127472 measured differential
stability of immature and mature receptor components in human B-cell
lines. Limit effective tagging to immature CD79B equivalents in assembled
cargo. The direct acceptor within each complex remains unresolved.
No downstream signaling or surface receptor fate modeled.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l09_spop as crl3, l09_turnover as p, l11_copii as coat
from runs.contributions.l09_erad import extracted
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ERRelease(Component):
    source = (
        "PMID 32127472 motivates an ER-associated disposal branch. Assume "
        "tagged cargo enters shared extracted ER clients after 1 T, comparable "
        "to COPII transit. Free extraction machinery and energy are implicit. "
        "Count this entry before pooling with HRD1 cargo."
    )
    tagged: Stock = reads_amount(U)
    pooled: Stock = reads_amount(U)
    clearance = parameter(1 / T, nonnegative=True)
    extract = flow(source=tagged, target=pooled, rate=clearance * tagged, publish_total=True)


receptor = cell.stock(cytosol, "available_klhl14_dimers", U)
active = cell.stock(cytosol, "active_crl3_klhl14", U)
client = cell.stock(cytosol, "er_cd79b_cargo", U)
tagged = cell.stock(cytosol, "er_tagged_cd79b", U)
loaded = cell.stock(cytosol, "copii_cd79b", U)
outbound = cell.stock(cytosol, "outbound_cd79b", U)
arrived = cell.stock(cytosol, "golgi_cd79b", U)
assembly = crl3.Assembly(core=crl3.core_c, adaptor=receptor, active=active).named("assemble_klhl14")
tagging = crl3.Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_cd79b")
export = coat.Budding(cargo=client, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=arrived).named("export_cd79b")
release = ERRelease(tagged=tagged, pooled=extracted)
parts: tuple[Component, ...] = (
    assembly, tagging, export, release, p.Access(pool=client).named("cd79b_access"),
    synthesis(receptor, 0 * U / T, source="Single adaptor pulse, no continued input."),
    degradation(active, 0.1 / T, source="Borrow KLHL5 assembled lifetime of 10 T."),
)
# Add a client pulse with or without receptor. ER and Golgi states use
# l11_copii membrane indexing. No constitutive B-cell input assumed.
start: dict[Stock, Quantity] = {
    receptor: 0 * U, active: 0 * U, client: 0 * U, tagged: 0 * U,
    loaded: 0 * U, outbound: 0 * U, arrived: 0 * U,
}
