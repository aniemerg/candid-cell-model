"""PMID 22972877. Select cardiac filamin C turnover by FBXL22.
PMID 17379241 supports FLNC dimers. Assume only mobile dimers
can expose chains by dissociation and that bound contacts protect
the dimer. No universal cardiac turnover inferred from liver data.

At fixed FLNC input compare sarcoglycan reinforcement and proteasome
availability across FBXL22 supply. Count two chains in all dimer
states and one in free, tagged, processing and peptide equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_fbxo17 import core, ScfAssembly, Tagging, donor, Delivery, Process, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilaminExchange(Component):
    source = (
        "Assume 1 T fractional pairing at unit chain input, 10 T "
        "dimer lifetime as for the sarcoglycan bridge. Resolve one "
        "donor package and proteasome visit per tagged chain."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=on * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    separate = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, chain)])


receptor, ligase, chain, tagged, occupied, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_fbxl22", "scf_fbxl22", "exposed_flnc_chain", "tagged_flnc",
        "proteasome_flnc", "flnc_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    FilaminExchange(chain=chain, pair=dimer),
    Access(pool=chain).named("flnc_chain_access"),
    Access(pool=receptor).named("fbxl22_access"),
    synthesis(receptor, 0 * U / T, source="Conditional cardiac FBXL22 supply."),
    degradation(receptor, 0.1 / T, source="Borrow SCF receptor 10 T lifetime, free only."),
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxl22"),
    Tagging(ligase=ligase, donor=donor, client=chain, tagged=tagged).named("tag_flnc"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_flnc"),
    Process(bound=occupied, free=free, products=products).named("process_flnc"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
