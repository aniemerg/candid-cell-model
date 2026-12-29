"""Competing CDC42-dependent elongation at preexisting barbed ends.

Q8IVF7. PMC5364437 Fig. 1f reports up to ~45 subunits/s for
FMNL2-21P versus at most 30 for FMNL3 near 1 µM profilactin in
vitro. Use the ratio of these upper values as an illustrative
relative rate only. No conversion from seconds or concentration.
Assume permissive profilin and nucleotide, excluding new nucleation.

Vary membrane-ready FMNL3 at fixed FMNL2 and active CDC42. Compare
CapG capture and summed elongation. Count each recruited dimer with
one CDC42-GTP, growing also with one end and one terminal ACTB.
Only the common monomer pool supplies additional filament.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l12_fmnl2_end as ends
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeFormin(ends.BarbedGrowth):
    source = (
        "Transfer FMNL2 unit recruitment and capture, 2 T GTPase "
        "residence and 4 T end dwell. Scale elongation by 30/45."
    )


free, recruited, growing = (cell.stock(cytosol, label, U) for label in (
    "membrane_ready_fmnl3", "cdc42_fmnl3", "cdc42_fmnl3_terminal_actb",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("fmnl3_free_access"),
    Access(pool=recruited).named("cdc42_fmnl3_access"),
    synthesis(free, 0 * U / T, source="Optional competent dimer input."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime beyond the end-binding pulse."),
    AlternativeFormin(free=free, switch=ends.active, recruited=recruited, end=ends.vacant,
                      polymer=ends.filament, growing=growing, monomer=ends.actb_protein,
                      extend=(30 / 45) / (U * T)),
)
start: dict[Stock, Quantity] = {free: 0 * U, recruited: 0 * U, growing: 0 * U}
