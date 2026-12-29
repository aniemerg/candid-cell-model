"""R-HSA-8939706, PMID 26778333. Select an osteoblast-like
RUNX2 pulse, keeping CKS1 as a passenger of existing SCF-SKP2.
Compare cytosolic WWP1 encounter and nuclear p27 commitment.
Each bound intermediate retains SKP2. Count the stage index
in Ub, plus one on recruited E2 and three through processing.
No lysine identity or glucose response assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_klhdc10 import TailCapture, TailTagging
from runs.contributions.l09_nosip import loaded, idle, ubiquitin
from runs.contributions.l09_skp2 import active, nuclear_slots
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_wwp1 import client
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class RunxTraffic(CoreExchange):
    source = "Assume free RUNX2 exchanges in 1 T in either direction. Transport work implicit."


class RunxScfDock(TailCapture):
    source = (
        "R-HSA-8939688. Borrow 1/(U T) productive binding and "
        "1/T release after three transfers. No tail requirement."
    )


class RunxTransfer(TailTagging):
    source = (
        "Use UBE2D3 as nuclear proxy for all three transfers. "
        "Borrow 1/(U T) recruitment and 1/T transfer."
    )


class RunxClearance(Component):
    source = (
        "Assume all three Ub recovered at proteolysis, buffered "
        "motor work and shared 0.75/T completion as for p27."
    )
    busy: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    digest = cycle(rate=completion * busy,
                   per_cycle=[move(1, busy, slots), form(1, product), form(3, ub)],
                   publish_extent=True)


nuclear, tagged, busy, peptides = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_runx2", "triub_runx2", "proteasome_triub_runx2", "runx2_peptide_equivalents",
))
stages = tuple(cell.stock(nucleus, f"skp2_runx2_ub{i}", U) for i in range(4))
docked = tuple(cell.stock(nucleus, f"ube2d3_ub_skp2_runx2_ub{i}", U) for i in range(3))
parts: tuple[Component, ...] = (
    RunxTraffic(cyt=client, nuc=nuclear),
    Access(pool=nuclear).named("nuclear_runx2_access"),
    RunxScfDock(client=nuclear, ligase=active, bound=stages[0], finished=stages[3], product=tagged),
    *(RunxTransfer(occupied=stages[i], package=loaded, e2=idle, complexed=docked[i],
                   tagged=stages[i+1]).named(f"skp2_runx2_transfer_{i+1}") for i in range(3)),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_skp2_runx2"),
    RunxClearance(busy=busy, slots=nuclear_slots, product=peptides, ub=ubiquitin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *stages, *docked)}
