"""ZBED1-driven release of the localized CHD3 NuRD complex.

R-HSA-8956365 and PMID 27068747 link human CHD3 K1971 SUMO1
transfer to chromatin release. Apply to the existing MBD3-GATAD2A
cohort. Assume the motor remains assembled and excluded from targeting
until editing. Retain bulk HDAC activity at the soluble assembled rate.

Tagging frees one targeting site and lowers localized closure capacity.
Count tagged assemblies in CHD3 and every bridge partner balance but
exclude them from the site balance. Each holds one SUMO1, returned
by pooled editing before the original CHD3 recruitment can recur.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.acetylation import Deacetylation
from runs.contributions.l07_chd3 import assembled, localized, sites
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class Chd3Eviction(Component):
    source = "PMID 27068747. Borrow ARF unit-input transfer and effective 0.5/T editing."
    ligase: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    evict = cycle(rate=k * ligase * localized * loaded,
                  per_cycle=[move(1, localized, tagged), form(1, site), move(1, loaded, empty)],
                  publish_extent=True)
    edit = cycle(rate=off * tagged, per_cycle=[move(1, tagged, assembled), form(1, sumo)])


ligase = cell.stock(nucleus, "active_zbed1", U)
tagged = cell.stock(nucleus, "sumo1_chd3_mbd3_gatad2a_nurd", U)
parts: tuple[Component, ...] = (
    Chd3Eviction(ligase=ligase, localized=localized, site=sites, tagged=tagged, assembled=assembled,
                 loaded=charged, empty=free, sumo=released),
    Deacetylation(catalyst=tagged, substrate=acetylated, recovered=unmarked).named("sumo_chd3_erase"),
    RemodelerAccess(pool=localized).named("localized_chd3_access"),
    synthesis(ligase, 0 * U / T, source="Conditional ZBED1 pulse."),
    degradation(ligase, 0.1 / T, source="Borrow PIAS1 10 T nuclear lifetime."),
)
start: dict[Stock, Quantity] = {ligase: 0 * U, tagged: 0 * U}
