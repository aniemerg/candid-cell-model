"""SCF-FBXL6 uses the same donor budget as degradative cytosolic ligases.

R03 Q8N531 row 541649 IPI, SKP1 association. PMID 32576198 Fig 3
reports K63 ubiquitylation and stabilization of HSP90AA1 in cultured
human liver tumor cells. Borrow direction only. Test a protected state
with reversible editing rather than routing every tag to degradation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_fbxo17 import core
from runs.contributions.l09_kdm2a import ScfAssembly
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Unmask(Component):
    source = (
        "Assume pooled constitutive editing with 2 T mean protection. "
        "Record removed packages separately. They are neither activated "
        "donors nor an inferred number of free ubiquitin monomers."
    )
    protected: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    editing = parameter(0.5 / T, nonnegative=True)
    erase = cycle(rate=editing * protected,
                  per_cycle=[spend(1, protected), form(1, available), form(1, removed)])


receptor = cell.stock(cytosol, "free_fbxl6", U)
active = cell.stock(cytosol, "active_scf_fbxl6", U)
client = cell.stock(cytosol, "unmodified_hsp90aa1", U)
protected = cell.stock(cytosol, "k63_hsp90aa1", U)
removed = cell.stock(cytosol, "hsp90aa1_detached_packages", U)
assembly = ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_fbxl6")
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=protected).named("tag_hsp90aa1")
parts: tuple[Component, ...] = (
    assembly, tagging, Unmask(protected=protected, available=client, removed=removed),
    Access(pool=active).named("fbxl6_access"), Access(pool=client).named("hsp90aa1_access"),
    synthesis(receptor, 0.05 * U / T, source="Match FBXO17 receptor supply."),
    degradation(active, 0.1 / T, source="Match FBXO17 whole assembly loss."),
    synthesis(client, 0.05 * U / T, source="Assume replacement of 0.5 U unmodified client."),
    degradation(client, 0.1 / T, source="Assume only unprotected molecules retire over 10 T."),
)
# Client plus protected changes by net turnover. Protected plus removed
# counts donor draw competing with the FBXO17 route.
start: dict[Stock, Quantity] = {
    receptor: 0.5 * U, active: 0 * U, client: 0.5 * U, protected: 0 * U, removed: 0 * U,
}
