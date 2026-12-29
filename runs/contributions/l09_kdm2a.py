"""CPX-2538 inferred by paralogy. CUL1(0) leaves multiplicity unresolved.
Use one functional SKP1–CUL1–RBX1 set per receptor. Human HEK-293T
ubiquitylation and SH-SY5Y protein abundance experiments
doi:10.1038/s42003-025-07644-5 support nuclear beta-catenin as a client.
Restrict to an eligible pulse, omitting demethylation and tag reversal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_polr1a as pol, l09_turnover as p
from runs.contributions.l09_spop import nuclear_slots, nuclear_donor, Tagging
from runs.contributions.l09_erad import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ScfAssembly(Component):
    source = (
        "CPX-2538 and CPX-2319. Use a preactivated common nuclear core. "
        "Assume 1 T recruitment at 1 U core and 2 T residence."
    )
    core: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=binding * core * receptor,
                     per_cycle=[spend(1, core), spend(1, receptor), form(1, active)])
    release = cycle(rate=exchange * active,
                    per_cycle=[spend(1, active), form(1, core), form(1, receptor)])


core = cell.stock(nucleus, "competent_scf_core", U)
receptor = cell.stock(nucleus, "free_kdm2a", U)
active = cell.stock(nucleus, "active_scf_kdm2a", U)
client = cell.stock(nucleus, "eligible_beta_catenin", U)
tagged = cell.stock(nucleus, "tagged_beta_catenin", U)
occupied = cell.stock(nucleus, "proteasome_beta_catenin", U)
products = cell.stock(nucleus, "beta_catenin_peptide_equivalents", U)
assembly = ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_kdm2a")
renewal = ScfAssembly(core=core, receptor=pol.fbxl14, active=pol.active).named("assemble_fbxl14")
tagging = Tagging(ligase=active, donor=nuclear_donor, client=client, tagged=tagged).named("tag_ctnnb1")
parts: tuple[Component, ...] = (
    assembly, renewal, tagging,
    synthesis(core, 0.1 * U / T, source="Assume supply replacing one U assembled core over 10 T."),
    synthesis(receptor, 0.05 * U / T, source="Assume half FBXL14 supply in this comparison."),
    degradation(active, 0.1 / T, source="Assume whole-complex retirement as for FBXL14."),
    p.Access(pool=core).named("scf_core_access"),
    p.Access(pool=active).named("kdm2a_access"),
    p.Access(pool=pol.active).named("fbxl14_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_ctnnb1"),
    p.Process(bound=occupied, free=nuclear_slots, products=products).named("process_ctnnb1"),
)
# Free core plus both assemblies changes by core supply and whole-complex
# losses. Compare with binding off for KDM2A while holding POLR1A stress fixed.
start: dict[Stock, Quantity] = {
    core: 0.5 * U, receptor: 0.5 * U, active: 0 * U, client: 0.25 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
