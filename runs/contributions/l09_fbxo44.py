"""Q9H4M3. PMID 23086937 supports SCF-FBXO44 ubiquitination of
full-length BRCA1 in vitro. Select only the nuclear cohort with an
accessible N terminus. Exclude the distinct CUL4B branch (PMID
25970626). Compare CRY1 disposal with a fixed BRCA1 pulse at matched
SCF capacity. Count held in BRCA1, receptor and core totals and busy
in both nuclear capacity and BRCA1 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_kdm2a import ScfAssembly, core
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class BrcaRecognition(PerRecognition):
    source = (
        "Borrow CRY1 capture and effective precharged chain transfer "
        "at 1/(U T), spontaneous release 0.5/T. Assume one accessible "
        "client per ligase and return the intact SCF after transfer."
    )


receptor, ligase, client, held, tagged, busy, retired = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_fbxo44", "scf_fbxo44", "accessible_brca1", "scf_fbxo44_brca1",
        "tagged_brca1", "proteasome_brca1", "retired_brca1",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxo44"),
    BrcaRecognition(ligase=ligase, client=client, bound=held, package=nuclear_donor, tagged=tagged),
    Access(pool=receptor).named("free_fbxo44_access"),
    Access(pool=ligase).named("scf_fbxo44_access"),
    Access(pool=held).named("scf_fbxo44_brca1_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_brca1"),
    Process(bound=busy, free=nuclear_slots, products=retired).named("process_brca1"),
    synthesis(receptor, 0 * U / T, source="Optional nuclear receptor pulse."),
    degradation(receptor, 0.1 / T, source="Borrow 10 T free lifetime from FBXO46."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
