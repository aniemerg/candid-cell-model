"""PER1 recognition and disposal share cytosolic SCF with FBXO17.

Reactome R-HSA-9932506 and PMID 15917222 support CK1-dependent PER1
binding and degradation. Select BTRC from the two recognition options.
Supply an already phosphorylated cytosolic PER1 cohort. The l07_clock
family pool has unresolved isoforms and its own turnover, so this pulse
does not remove additional bulk PER. Count the complex toward both the
PER1 total and SCF occupancy until donor-dependent release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo17 import core
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_kdm2a import ScfAssembly
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PerRecognition(Component):
    source = (
        "Assume one phosphodegron per eligible PER1. Borrow SCF assembly "
        "encounter and dissociation scales. One precharged E2 package "
        "commits one client in 1 T at 1 U donor, with immediate E3 reuse. "
        "No tag reversal or release of free ubiquitin in this cohort."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, client)])
    tag = cycle(rate=transfer * bound * package,
                per_cycle=[spend(1, bound), spend(1, package), form(1, ligase), form(1, tagged)],
                publish_extent=True)


receptor = cell.stock(cytosol, "free_btrc", U)
active = cell.stock(cytosol, "active_scf_btrc", U)
client = cell.stock(cytosol, "phospho_per1", U)
bound = cell.stock(cytosol, "scf_btrc_phospho_per1", U)
tagged = cell.stock(cytosol, "tagged_phospho_per1", U)
occupied = cell.stock(cytosol, "proteasome_per1", U)
products = cell.stock(cytosol, "per1_peptide_equivalents", U)
assembly = ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_btrc")
reaction = PerRecognition(ligase=active, client=client, bound=bound, package=donor, tagged=tagged)
parts: tuple[Component, ...] = (
    assembly, reaction,
    Access(pool=active).named("btrc_access"), Access(pool=bound).named("bound_per1_access"),
    synthesis(receptor, 0.05 * U / T, source="Borrow FBXO17 supply scale."),
    degradation(active, 0.1 / T, source="Borrow FBXO17 lifetime, client-bound ligase protected."),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_per1"),
    Process(bound=occupied, free=free, products=products).named("process_per1"),
)
# Match FBXO17 receptor input. Vary the optional PER1 pulse at fixed GSK3B.
start: dict[Stock, Quantity] = {
    receptor: 0.5 * U, active: 0 * U, client: 0 * U, bound: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
