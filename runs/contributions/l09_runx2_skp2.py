"""R-HSA-8939706, PMID 26778333. Select an osteoblast-like
RUNX2 pulse, keeping CKS1 as a passenger of existing SCF-SKP2.
Compare cytosolic WWP1 encounter and nuclear p27 commitment.
Each bound intermediate retains SKP2. Count the stage index
in Ub, plus one on recruited E2 and three through processing.
No lysine identity assigned.

The glucose response this file used to leave out is now in the dock
step. Wei 2015 (PMID 26091038, Cell, osteoblasts and Runx2-null
mice) shows glucose enters osteoblasts through Glut1 and favours
differentiation by suppressing the AMPK-dependent proteasomal
degradation of Runx2, with raised blood glucose restoring collagen
synthesis in Runx2-null osteoblasts. So productive docking now needs
active AMPK and is suppressed by cytosolic glucose, both read from
the pools the cell already has, and both as direction only: the
paper reports no rate. See RunxScfDock for what the two constants are
and for what this does to the previous unconditional rate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_klhdc10 import TailTagging
from runs.contributions.l09_nosip import loaded, idle, ubiquitin
from runs.contributions.l09_skp2 import active, nuclear_slots
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_wwp1 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ampk import active as ampk
from runs.nuclear_inventory import cell, nucleus


class RunxTraffic(CoreExchange):
    source = "Assume free RUNX2 exchanges in 1 T in either direction. Transport work implicit."


class RunxScfDock(Component):
    """R-HSA-8939688, with the glucose response of PMID 26091038.

    Borrow 1/(U T) productive binding and 1/T release after three
    transfers. No tail requirement. Docking is then gated twice, both
    directions measured and neither rate reported.

    AMPK is required: the factor is AMPK/(0.4 U + AMPK), the half
    constant being the standing active AMPK amount l10_ampk starts
    with, so the gate is 0.5 at rest, approaches 1 at saturating AMPK
    and is 0 without it. Glucose suppresses: the factor is
    1.32 U/(1.32 U + glucose), reusing the GLUT1 glucose half
    saturation l08_glut1 already carries from PMID 3993905, Km 6.6 mM
    at 1 U = 5 mM. Both constants are values already in this cell
    rather than new ones, and both are replaceable.

    What this does to the earlier behaviour: the rate that used to be
    unconditional is now the rate at saturating AMPK with no glucose,
    and at the standing 0.4 U AMPK with no glucose it is half that.
    Detachment after the third transfer is untouched, so a complex
    already formed finishes whatever glucose does. The AMPK pool is
    read, not spent, and glucose is read, not consumed, so this gate
    adds no draw on either; the glucose that AMPK itself responds to
    is still the energy balance of l10_ampk.
    """

    source = __doc__
    client: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ampk: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ampk_half = parameter(0.4 * U, within=(0.001, 1000))
    glucose_half = parameter(1.32 * U, within=(0.001, 1000))
    dock = cycle(
        rate=binding * client * ligase
        * ampk / (ampk_half + ampk) * glucose_half / (glucose_half + glucose),
        per_cycle=[spend(1, client), spend(1, ligase), form(1, bound)],
    )
    detach = cycle(
        rate=release * finished,
        per_cycle=[spend(1, finished), form(1, ligase), form(1, product)],
        publish_extent=True,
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
    RunxScfDock(client=nuclear, ligase=active, bound=stages[0], finished=stages[3],
                product=tagged, ampk=ampk, glucose=glucose),
    *(RunxTransfer(occupied=stages[i], package=loaded, e2=idle, complexed=docked[i],
                   tagged=stages[i+1]).named(f"skp2_runx2_transfer_{i+1}") for i in range(3)),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_skp2_runx2"),
    RunxClearance(busy=busy, slots=nuclear_slots, product=peptides, ub=ubiquitin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *stages, *docked)}
