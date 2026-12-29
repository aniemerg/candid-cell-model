"""Q9UKT8. doi:10.1038/ncomms14002 supports human FBXW2
recognition and turnover of SKP2. Assume a nuclear encounter
with exposed SKP2 only outside its assembled SCF. Treat CKS1
availability as a competence condition without co-disposal.
Compare p27 tagging with and without FBXW2 at matched CUL1.
Include held in both SKP2 and FBXW2 totals, but count one core
there. Tagged, busy and retired each retain one SKP2 equivalent.
"""
from runs.contributions.l09_skp2 import receptor as client
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_kdm2a import ScfAssembly, core
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Skp2Recognition(PerRecognition):
    source = (
        "Borrow CRY1 capture and effective precharged chain transfer "
        "at 1/(U T), spontaneous release 0.5/T. Assume one accessible "
        "client per ligase and return the intact SCF after transfer."
    )


receptor, ligase, held, tagged, busy, retired = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_fbxw2", "scf_fbxw2", "scf_fbxw2_skp2",
        "tagged_skp2", "proteasome_skp2", "retired_skp2",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxw2"),
    Skp2Recognition(ligase=ligase, client=client, bound=held, package=nuclear_donor, tagged=tagged),
    Access(pool=client).named("free_skp2_access"),
    Access(pool=receptor).named("free_fbxw2_access"),
    Access(pool=ligase).named("scf_fbxw2_access"),
    Access(pool=held).named("scf_fbxw2_skp2_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_skp2"),
    Process(bound=busy, free=nuclear_slots, products=retired).named("process_skp2"),
    synthesis(receptor, 0 * U / T, source="Optional nuclear receptor pulse."),
    degradation(receptor, 0.1 / T, source="Borrow 10 T free lifetime from FBXO46."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
