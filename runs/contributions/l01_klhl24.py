"""Optional KLHL24-dependent turnover of accessible keratin 14.

PMID 27798626 supports CUL3-RBX1 substrate recognition and K14
ubiquitination. Test basal receptor activity on the soluble, unpaired
human K14 fraction only. Do not extrapolate variant abundance or
assume turnover of filaments. Use existing K14 allocation and charged
donors. Borrow KLHL15 dimer/core stoichiometry and SPOP transfer law.

Compare K5 pairing and cytosolic proteasome demand at matched TP63
and varying adaptor. Each tagged, engaged or processed chain counts
once in translated K14, each K5/K14 tetramer twice. Return one
proteasome slot per processed equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_tp63 import k14
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


adaptor, active, tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "klhl24_dimer", "active_crl3_klhl24", "tagged_krt14", "proteasome_krt14",
    "krt14_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl24"),
    Tagging(ligase=active, donor=donor, client=k14, tagged=tagged).named("tag_krt14"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_krt14"),
    Process(bound=busy, free=free, products=products).named("process_krt14"),
    synthesis(adaptor, 0 * U / T, source="Optional finite KLHL24 dimer cohort."),
    degradation(active, 0.1 / T, source="Borrow KLHL15 intact ligase 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
