"""Resolve one optional late cytosolic 40S maturation route.

Q9BRS2 and PMID 22072790 support RIOK1 dependence and factor recycling.
Human late pre-40S structures (PMID 33908345) support ATP-loaded RIOK1
and RPS26 displacement of PNO1, NOB1 cleavage, then RIOK1 departure.
Use ATP hydrolysis for this reaction. No serine target is assigned
from the generic kinase annotation.

A selected fraction of l05_processome.immature completes nuclear steps
and export carrying PNO1 and NOB1, initially supplied as free functional
sets. Compare RIOK1 at fixed sets and RPS26. Count the diverted subunit
in late, locked or cleaved states until release into existing mature 40S.
RPS26 stays in the particle. Each returned set accompanies one cut,
and each released kinase returns one ADP. Follow 60S pairing downstream.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_processome import immature, mature
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmallSubunitRelease(Component):
    source = (
        "Assume one recycling NOB1-PNO1 set per precursor, rapid nuclear "
        "return and one ATP per productive RIOK1 encounter. Lump eS26 "
        "capture with PNO1 displacement. Assign hydrolysis to the cleavage "
        "interval. Use 1 T unit-input delays as for processome exit and "
        "2/T access to free kinase including loss. Buffer water."
    )
    precursor: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    trailer: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    export = parameter(1 / (U * T), nonnegative=True)
    engagement = parameter(1 / (U * U * U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    arrive = cycle(rate=export * precursor * sets,
                   per_cycle=[move(1, precursor, late), spend(1, sets)], publish_extent=True)
    license = cycle(rate=engagement * late * kinase * protein * atp,
                    per_cycle=[move(1, late, locked), spend(1, kinase), spend(1, protein), spend(1, atp)])
    cut = cycle(rate=cleavage * locked,
                per_cycle=[move(1, locked, cleaved), form(1, sets), form(1, trailer), form(1, phosphate)],
                publish_extent=True)
    release = cycle(rate=departure * cleaved,
                    per_cycle=[move(1, cleaved, mature), form(1, kinase), form(1, adp)], publish_extent=True)


active, sets, late, rps26, locked, cleaved, trailer = (
    cell.stock(cytosol, name, U) for name in (
        "free_riok1", "available_nob1_pno1_sets", "late_pre40s_18se", "available_rps26",
        "riok1_atp_rps26_pre40s", "riok1_adp_40s", "excised_18se_trailer",
    )
)
route = SmallSubunitRelease(precursor=immature, sets=sets, late=late, kinase=active, protein=rps26,
                            atp=atp_c, locked=locked, cleaved=cleaved, trailer=trailer,
                            phosphate=phosphate_c, adp=adp_c, mature=mature)
supply = synthesis(active, 0.025 * U / T, source="Assume steady free kinase at processome scale 0.25 U.")
loss = degradation(active, 0.1 / T, source="Assume 10 T free lifetime with bound enzyme protected.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {
    active: 0.25 * U, sets: 0 * U, late: 0 * U, rps26: 0 * U, locked: 0 * U, cleaved: 0 * U, trailer: 0 * U,
}


# RIOK1 (UniProt Q9BRS2, RHEA:17989) supplies the cytosol pool read by SmallSubunitRelease.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RIOK1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
