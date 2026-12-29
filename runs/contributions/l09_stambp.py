"""O95630. PMID 15314065 and PMC4722476 support K63 chain
cleavage by AMSH and distinguish STAM-dependent longer-chain
preference. Model soluble basal enzyme on free diubiquitin only.
Assume mutual exclusion with SMAD6 and restrict to the unmarked
form as a coverage boundary. No assigned effect of phosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_amsh import free
from runs.contributions.l09_stambpl1 import K63Recovery
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import chain, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleAMSH(K63Recovery):
    source = (
        "Borrow illustrative AMSH-LP capture 1/(U T), escape 0.5/T "
        "and turnover 1/T. Assay concentrations cannot calibrate U. "
        "One held dimer returns two ubiquitins to E1 supply."
    )


bound = cell.stock(cytosol, "amsh_k63_diub", U)
parts: tuple[Component, ...] = (
    SolubleAMSH(enzyme=free, chain=chain, bound=bound, monomer=ubiquitin),
    Access(pool=chain).named("free_k63_diub_access"),
    Access(pool=bound).named("amsh_diub_access"),
    synthesis(free, 0 * U / T, source="Retain optional pulse shared with SMAD6."),
    degradation(free, 0.1 / T, source="Borrow 10 T free lifetime from AMSH-LP."),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
