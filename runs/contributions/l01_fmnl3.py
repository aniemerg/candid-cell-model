"""Competing CDC42-dependent elongation at preexisting barbed ends.

Q8IVF7. PMC5364437 Fig. 1f reports up to ~45 subunits/s for
FMNL2-21P versus at most 30 for FMNL3 near 1 µM profilactin in
vitro. Use the ratio of these upper values as an illustrative
relative rate only. No conversion from seconds or concentration.
R-HSA-5665767. Select PFN2, assume permissive nucleotide and no
new nucleation. Apply the ratio to saturated handoff alone.

Vary membrane-ready FMNL3 at fixed FMNL2 and active CDC42. Compare
CapG capture and summed elongation. Count each recruited dimer with
one CDC42-GTP, growing also with one end and one terminal ACTB.
Loaded also holds one PFN2 and a second ACTB from the shared pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l12_fmnl2_end as ends
from runs.contributions.l01_pfn2 import free as profilin, bound as cargo
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeFormin(Component):
    source = (
        "Transfer FMNL2 unit recruitment and capture, 2 T GTPase "
        "residence and 4 T end dwell. Scale 1/T reference handoff "
        "by 30/45. Release the end only after PFN2 has left."
    )
    free: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    extend = parameter((30 / 45) / T, nonnegative=True)
    bind = cycle(rate=on * free * switch,
                 per_cycle=[move(1, free, recruited), spend(1, switch)])
    leave = cycle(rate=off * recruited, per_cycle=[move(1, recruited, free), form(1, switch)])
    attach = cycle(rate=capture * recruited * end * polymer,
                   per_cycle=[move(1, recruited, growing), spend(1, end), spend(1, polymer)])
    detach = cycle(rate=release * growing,
                   per_cycle=[move(1, growing, recruited), form(1, end), form(1, polymer)])
    elongate = cycle(rate=extend * loaded,
                     per_cycle=[move(1, loaded, growing), form(1, polymer), form(1, profilin)],
                     publish_extent=True)


class Fmnl3Loading(SkaPairing):
    source = "Borrow DAAM1 profilactin capture at 1/(U T) and 2 T escape."


free, recruited, growing = (cell.stock(cytosol, label, U) for label in (
    "membrane_ready_fmnl3", "cdc42_fmnl3", "cdc42_fmnl3_terminal_actb",
))
loaded = cell.stock(cytosol, "cdc42_fmnl3_terminal_actb_pfn2_actb", U)
parts: tuple[Component, ...] = (
    Fmnl3Loading(first=growing, second=cargo, pair=loaded),
    Access(pool=growing).named("fmnl3_terminal_access"),
    Access(pool=loaded).named("fmnl3_loaded_access"),
    Access(pool=free).named("fmnl3_free_access"),
    Access(pool=recruited).named("cdc42_fmnl3_access"),
    synthesis(free, 0 * U / T, source="Optional competent dimer input."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime beyond the end-binding pulse."),
    AlternativeFormin(free=free, switch=ends.active, recruited=recruited, end=ends.vacant,
                      polymer=ends.filament, growing=growing, loaded=loaded, profilin=profilin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, recruited, growing, loaded)}
