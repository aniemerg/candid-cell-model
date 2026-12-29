"""Q08AD1, PMID 24486153, CAMSAP2 minus-end stabilization.
doi:10.1016/j.devcel.2016.08.009 supports Golgi attachment via
AKAP450 and myomegalin. Resolve an existing noncentrosomal end
separately from gamma-TuRC nucleation. Q5VU43, PMID 27666745.
Assume a finite CAMSAP2-facing myomegalin cohort loads on docked
AKAP450 first. Its separate nucleation role remains implicit.
Compare anchored ends and CCDC170 capture at fixed AKAP450 with
varying myomegalin. Each ready, anchored or CCDC170-held state
retains one myomegalin and one GM130:AKAP450 unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_akap9 import docked
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MinusEndCapture(Component):
    source = (
        "Interpret supplied vacancies as ends already included in the "
        "common lattice. Reserve one terminal dimer per effective patch "
        "until release. Assume Golgi retention temporarily occupies one "
        "GM130:AKAP450 unit, delaying ring capture without direct steric "
        "competition inferred. Use 1 T unit encounters and 2 T Golgi "
        "residence as for gamma rings. Assume 4 T end residence."
    )
    end: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    attach = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    protect = cycle(rate=capture * end * lattice * factor,
                    per_cycle=[move(1, end, protected), spend(1, lattice), spend(1, factor)])
    expose = cycle(rate=off * protected,
                   per_cycle=[move(1, protected, end), form(1, lattice), form(1, factor)])
    tether = cycle(rate=attach * protected * golgi,
                   per_cycle=[move(1, protected, anchored), spend(1, golgi)], publish_extent=True)
    detach = cycle(rate=release * anchored, per_cycle=[move(1, anchored, protected), form(1, golgi)])


class LoadMyomegalin(BAF45Binding):
    source = (
        "Assume one myomegalin per CAMSAP2-facing AKAP450 scaffold. "
        "Match end tethering at 1/(U T) association and 0.5/T release. "
        "Only the unoccupied scaffold releases myomegalin."
    )


myomegalin = cell.stock(cytosol, "camsap2_accessible_myomegalin", U)
ready = cell.stock(cytosol, "gm130_akap450_myomegalin", U)
end, factor, protected, anchored = (
    cell.stock(cytosol, name, U) for name in (
        "noncentrosomal_minus_ends", "free_camsap2", "camsap2_end", "golgi_akap450_camsap2_end",
    )
)
parts: tuple[Component, ...] = (
    LoadMyomegalin(scaffold=docked, partner=myomegalin, assembled=ready),
    Access(pool=ready).named("myomegalin_scaffold_access"),
    # AKAP450 loading here and unpaired loss (l01b_pde4dip_akap9) both draw on free myomegalin.
    Access(pool=myomegalin).named("camsap2_myomegalin_access"),
    Access(pool=protected).named("camsap2_end_access"),
    MinusEndCapture(end=end, lattice=polymer, factor=factor, protected=protected,
                    golgi=ready, anchored=anchored),
)
# Compare Golgi ring recruitment at matched GM130 sites. Both bound
# states hold an end, CAMSAP2 and one lattice dimer.
start: dict[Stock, Quantity] = {s: 0 * U for s in (end, factor, protected, anchored, ready, myomegalin)}
