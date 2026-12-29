"""PARD6A-scaffolded SMURF1 tags DVL2-bound PRICKLE1 and returns the DVL2.

Reactome R-HSA-4608852 (release 99, Reaction): PRICKLE1 + Ub ->
Ub-PRICKLE1, catalysed by the PARD6A:pp-DVL2:SMURF complex at the
plasma membrane. PRICKLE1 reaches that complex through DVL. PMID
19379695 (mouse Smurf1/2 mutants and cultured cells): Smurfs engage
phosphorylated Dvl2 with Par6 and target Prickle1 for ubiquitination
and local loss. PMID 15937478 (Drosophila): Prickle binds Dishevelled,
competes with Diego for it and opposes Frizzled signalling. No rate
constant is reported in either.

The cell has no PRICKLE1. Declare one optional membrane pool. It
starts empty with no supply, so everything here is silent by default.
Give it the supported contact that makes it matter to other parts:
reversible binding to the free DVL2 of l06_dvl2, which takes that
DVL2 away from FZD6, PIP5K1B and KLHL12. Reuse the optional junctional
PARD6A of l09_smurf1_rhoa and the cytosolic SMURF1 of l09_smurf1 to
build the catalytic complex on the bound pair, lumping R-HSA-4608854.
DVL2 phosphorylation has no stock and is not resolved. SMURF2 is not
included. Tagging releases SMURF1, PARD6A and DVL2 intact.

Reuse competes with commitment at both contacts: the pair can part
and the complex can fall back to the pair. Tagged PRICKLE1 leaves on
the shared cytosolic proteasome in l09_prickle1_proteasome
(R-HSA-4608855), which owns that step and adds no pool here.

Compare, at equal DVL2 and FZD6, FZD6:DVL2 and PIP5K1B pairing across
PRICKLE1 pulses with and without PARD6A, and the SMURF1 left for
RUNX2 and RHOA. Implemented without execution. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_dvl2 import free as dvl2
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_smurf1 import active as smurf1
from runs.contributions.l09_smurf1_rhoa import par6
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrickleClearance(Component):
    source = (
        "R-HSA-4608852 and R-HSA-4608854, PMID 19379695 and "
        "15937478. Assumed, replaceable values: PRICKLE1 and DVL2 "
        "pair at 1/(U T) with 2 T residence. One PARD6A and one "
        "SMURF1 join the pair in a pooled step at 1/(U² T) with "
        "2 T residence. HECT transfer of one precharged package "
        "per PRICKLE1 at 1/(U T), chain length pooled. All three "
        "partners are released at transfer. All steps sit in one "
        "component, so the intermediates need no sharing policy."
    )
    prickle: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    sequester = cycle(rate=pairing * prickle * adaptor,
                      per_cycle=[move(1, prickle, pair), spend(1, adaptor)], publish_extent=True)
    separate = cycle(rate=parting * pair,
                     per_cycle=[move(1, pair, prickle), form(1, adaptor)])
    assemble = cycle(rate=assembly * pair * scaffold * ligase,
                     per_cycle=[move(1, pair, assembled), spend(1, scaffold), spend(1, ligase)])
    fall_back = cycle(rate=escape * assembled,
                      per_cycle=[move(1, assembled, pair), form(1, scaffold), form(1, ligase)])
    tag = cycle(rate=transfer * assembled * donor,
                per_cycle=[move(1, assembled, tagged), spend(1, donor), form(1, adaptor),
                           form(1, scaffold), form(1, ligase)], publish_extent=True)


prickle, pair, assembled, tagged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "membrane_prickle1", "prickle1_dvl2", "smurf1_pard6a_dvl2_prickle1", "ub_prickle1",
))
parts: tuple[Component, ...] = (
    PrickleClearance(prickle=prickle, adaptor=dvl2, pair=pair, scaffold=par6, ligase=smurf1,
                     assembled=assembled, donor=donor, tagged=tagged).named("l09b_smurf_prickle1"),
    Access(pool=prickle).named("l09b_membrane_prickle1_access"),
    synthesis(prickle, 0 * U / T, source="Optional PRICKLE1 input. No Translation makes it yet."),
    degradation(prickle, 0.05 / T, source="Assume 20 T free lifetime, protected while bound."),
)
# Pair counts one PRICKLE1 and one DVL2. Assembled adds one PARD6A and one
# SMURF1. Tagged counts one PRICKLE1 and one package. Free DVL2, PARD6A,
# SMURF1 and packages keep the policies already published for them.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
