"""Q8NEB5 RHEA:27449. Conditional PLPP5 near DGKA and PLPP4.

PMID 17590538 human DPPL2, apparent Km 41 µM for dioctanoyl DGPP
and 277 µM for dioctanoyl PA. Normalize both to the matched DPPL1
PA value 506 µM represented by 1 U in l10_plpp4. Ratios are proxies
for membrane preference. The lipid species and leaflet access in vivo
remain uncertain. Use only an explicitly supplied cytosol-facing
enzyme cohort. No basal DGPP synthesis assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import dag, pa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_plpp4 import dgpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DpplTwoCompetition(Component):
    source = (
        "Borrow PLPP4 shared-site 1/T turnover. Either hydrolysis "
        "releases phosphate. The PA product can instead be retained, "
        "and the DAG product can re-enter DGKA. Water and H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _first = (506 / 41) * diphosphate
    _second = (506 / 277) * mono
    _scale = turnover * enzyme / (1 * U + _first + _second)
    first = cycle(
        rate=_scale * _first,
        per_cycle=[move(1, diphosphate, mono), form(1, pi)], publish_extent=True,
    )
    second = cycle(
        rate=_scale * _second,
        per_cycle=[move(1, mono, lipid), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_accessible_plpp5", U)
route = DpplTwoCompetition(enzyme=active, diphosphate=dgpp, mono=pa, lipid=dag, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=dgpp).named("surface_dgpp_access"), Access(pool=pa).named("surface_pa_access"),
    synthesis(active, 0 * U / T, source="Conditional colocalized membrane cohort."),
    degradation(active, 0.05 / T, source="Borrow PLPP4 mean active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
