"""Conditional CMA capture removes GAPDH equivalents from triose oxidation.

R-HSA-9626276 and PMID 18644871 (isolated rat lysosomes, GAPDH uptake
and receptor assembly). Use lumenal HSP90 only, distinct from cytosolic
R2TP. R-HSA-9624158. Represent polymerization by two functional
units, a loaded docking site and a recruited receptor cohort. Both draw
from the same free capacity. Empty and HSPA8-engaged multimers still
carry two units until disassembly returns the recruited capacity.
No molecular copy number inferred for the translocon. Only a small
assumed accessible fraction of GAPDH is presented during induced CMA.
Basal GAPDH loss remains with l10_gapdh. Stop at lumenal delivery.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_gapdh import gapdh
from runs.nuclear_inventory import cell
from runs.expression_inventory import cytosol
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c


class LampTransition(Component):
    source = (
        "R-HSA-9615721. Assume presentation at 0.05/T at 0.25 U HSPA8, "
        "matching basal loss, and 1 T docking at 1 U sites. Allow one transition per T at 1 U lumenal chaperone. "
        "Premature HSP90 dissociation permits retry before uptake."
    )
    carrier: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    lumenal: Stock = reads_amount(U)
    exiting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    # Set to 0.2/(U T) under induced CMA. Zero disables the optional
    # presentation input when no accessible GAPDH cohort is specified.
    presentation = parameter(0 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    # R-HSA-9622840. Assume delivery HSPA8 leaves after 0.5 T on
    # average, faster than stabilization. Nucleotide exchange implicit.
    off_rate = parameter(2 / T, nonnegative=True)
    stabilize = parameter(1 / (U * T), nonnegative=True)
    # Match 1/T uptake scale at 0.25 U receptor. Free receptor
    # depletion by docking can slow polymerization.
    recruit = parameter(4 / (U * T), nonnegative=True)
    dissociate = parameter(0.5 / T, nonnegative=True)
    # R-HSA-9625188. Lumenal HSPA8 is physically distinct from
    # cytosolic delivery and reset HSPA8. Assume one per unfolded cargo,
    # maintaining the earlier 1/T uptake hazard at 0.25 U free. Lumenal
    # nucleotide cycling is implicit. Release supplies proteolysis.
    transport = parameter(4 / (U * T), nonnegative=True)
    # R-HSA-9626060. Keep one multimer occupied during lumenal exit.
    # Assume the same 0.5 T dwell as cytosolic delivery handoff.
    clearance = parameter(2 / T, nonnegative=True)
    discharge = parameter(1 / T, nonnegative=True)
    recycle_limit = parameter(3 / T, nonnegative=True)
    lumenal_access = share(lumenal, capacity=recycle_limit * lumenal, grant=proportional)
    limit = parameter(1 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    recognize = cycle(
        rate=presentation * donor * carrier,
        per_cycle=[move(1, donor, client), spend(1, carrier)],
        publish_extent=True,
    )
    disengage = cycle(
        rate=escape * client,
        per_cycle=[move(1, client, donor), form(1, carrier)],
        publish_extent=True,
    )
    dock = cycle(
        rate=capture * client * receptor,
        per_cycle=[move(1, receptor, ternary), spend(1, client)],
        publish_extent=True,
    )
    handoff = cycle(
        rate=off_rate * ternary,
        per_cycle=[move(1, ternary, docked), form(1, carrier)],
        publish_extent=True,
    )
    assemble = cycle(
        rate=stabilize * chaperone * docked,
        per_cycle=[move(1, docked, stable), spend(1, chaperone)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociate * stable,
        per_cycle=[move(1, stable, docked), form(1, chaperone)],
        publish_extent=True,
    )
    polymerize = cycle(
        rate=recruit * stable * receptor,
        per_cycle=[move(1, stable, pore), spend(1, receptor)],
        publish_extent=True,
    )
    uptake = cycle(
        rate=transport * pore * lumenal,
        per_cycle=[move(1, pore, exiting), form(1, chaperone), spend(1, lumenal)],
        publish_extent=True,
    )
    clear_pore = cycle(
        rate=clearance * exiting,
        per_cycle=[move(1, exiting, empty), form(1, held)],
        publish_extent=True,
    )
    unload = cycle(
        rate=discharge * held,
        per_cycle=[move(1, held, lumenal), form(1, delivered)],
        publish_extent=True,
    )


class LampDisassembly(Component):
    source = (
        "R-HSA-9626253, PMID 18644871. Cytosolic Hsc70 engages an empty "
        "multimer before returning a docking set. Assume one ATP cycle per "
        "set, 1 T per step at 1 U free partners. Model a recruitable cohort "
        "distinct from the implicit refolding capacity in l10_refolding."
    )
    vacant: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    # R-HSA-9626235, rat evidence. Assume a finite monomer residence
    # comparable to the initial handoff before either partner is reused.
    unbind = parameter(2 / T, nonnegative=True)
    split = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    available = share(free, capacity=limit * free, grant=proportional)
    engage = cycle(
        rate=bind * vacant * free,
        per_cycle=[move(1, vacant, occupied), spend(1, free)],
        publish_extent=True,
    )
    reset = cycle(
        rate=split * occupied * atp,
        per_cycle=[move(1, occupied, retained), form(1, monomer),
                   move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    recycle = cycle(
        rate=unbind * retained,
        per_cycle=[move(1, retained, monomer), form(1, free)],
        publish_extent=True,
    )


lys_hsc70 = cell.stock(lysosome, "lumenal_hspa8", U)
exiting = cell.stock(lysosome, "lamp2a_lumenal_hspa8_gapdh", U)
held = cell.stock(lysosome, "lumenal_hspa8_gapdh", U)
retained = cell.stock(lysosome, "lamp2a_monomer_hspa8", U)
presented = cell.stock(cytosol, "hspa8_gapdh", U)
hspa8 = cell.stock(cytosol, "recruitable_hspa8_cma", U)
empty = cell.stock(lysosome, "empty_lamp2a_multimer_sets", U)
engaged = cell.stock(lysosome, "lamp2a_multimer_hspa8", U)
receptor = cell.stock(lysosome, "lamp2a_docking_sets", U)
ternary = cell.stock(lysosome, "lamp2a_gapdh_hspa8", U)
docked = cell.stock(lysosome, "lamp2a_gapdh", U)
hsp90 = cell.stock(lysosome, "lumenal_hsp90_sets", U)
pore = cell.stock(lysosome, "lamp2a_gapdh_hsp90_multimer", U)
stable = cell.stock(lysosome, "lamp2a_gapdh_hsp90", U)
cargo = cell.stock(lysosome, "lumenal_gapdh", U)
parts: tuple[Component, ...] = (
    LampTransition(donor=gapdh, carrier=hspa8, client=presented,
                    receptor=receptor, ternary=ternary, docked=docked, chaperone=hsp90,
                   lumenal=lys_hsc70, held=held, exiting=exiting,
                   stable=stable, pore=pore, empty=empty, delivered=cargo),
    LampDisassembly(vacant=empty, free=hspa8, occupied=engaged, retained=retained,
                    monomer=receptor,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(lys_hsc70, 0.0125 * U / T, source="Effective delivery as for free CMA HSPA8."),
    degradation(lys_hsc70, 0.05 / T, source="Borrow free CMA HSPA8 lifetime."),
    synthesis(hspa8, 0.0125 * U / T, source="Assume balance at 0.25 U free."),
    degradation(hspa8, 0.05 / T, source="Borrow GAPDH 20 T lifetime for free HSPA8."),
)
# Match available docking sets to the free HSPA8 cohort. Finite chaperone cohort.
start: dict[Stock, Quantity] = {
    pore: 0 * U, exiting: 0 * U, lys_hsc70: 0.25 * U, held: 0 * U,
    retained: 0 * U, presented: 0 * U, empty: 0 * U, engaged: 0 * U, hspa8: 0.25 * U,
    receptor: 0.25 * U, ternary: 0 * U, docked: 0 * U, hsp90: 0.25 * U, stable: 0 * U, cargo: 0 * U,
}
