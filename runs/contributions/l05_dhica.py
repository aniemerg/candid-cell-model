"""MAR06889. PMID 11171088 supports human TYR oxidation of
DCT-derived DHICA even without TYRP1. Use reviewed P14679's
two DHICA per O2 and two buffered waters. Omit Human-GEM's
single-substrate peroxide assignment. Retain melanosomal TYR
and the existing l10_tyrp1 carboxylated quinone endpoint.

At fixed oxygen and DCT compare DHI turnover as DHICA enters
TYR, with copper-loaded TYRP1 absent or present. Count two C9
units per committed TYR and include free and DHI-bound sites
in the enzyme balance. Pigment polymer composition unresolved.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dct import dhica
from runs.contributions.l05_dhi import IndoleOxidation, acid, active, melanosome, oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tyrp1 import quinone
from runs.nuclear_inventory import cell


class CarboxylatedIndoleOxidation(IndoleOxidation):
    source = (
        "Assume l05_dhi 1 U effective substrate midpoint, unit "
        "oxygen and acidity scales, 1/T capture and oxidation. "
        "Commit the same free TYR stock to either pair."
    )


held = cell.stock(melanosome, "tyr_dhica_committed", U)
parts: tuple[Component, ...] = (
    Access(pool=dhica).named("dhica_oxidase_access"),
    CarboxylatedIndoleOxidation(enzyme=active, substrate=dhica, committed=held,
                                oxygen=oxygen, acid=acid, product=quinone),
)
start: dict[Stock, Quantity] = {held: 0 * U}
