"""SUMO1-SP3 can recruit Mi-2 at a conditional DHFR footprint.

R-HSA-3247493. PMID 18617891 Fig 6D supports SUMO-dependent Mi-2
recruitment at mouse Dhfr. Assume one CHD3-NuRD complex represents
the Mi-2 population here. No specific effect on DHFR output or global
closure is assigned. Retain bulk HDAC activity as in l07_chd3.

Both SP3 forms can compete for DHFR or the existing CCND1 site.
Only the tagged DHFR cohort can reserve the motor from other NuRD
docks. Allow deconjugation after release. Count each tagged footprint
once in SP3 and SUMO1 totals, including motor-bound material.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.acetylation import Deacetylation
from runs.contributions import l05_sp3 as sp3
from runs.contributions.l07_chd3 import assembled
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_pias1 import ReceptorLicensing, pias1
from runs.contributions.l10_senp import senp2
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Sp3Transfer(ReceptorLicensing):
    source = "PMID 12356736. Borrow PIAS1 receptor transfer coefficient 1/(U² T)."


class Sp3Editing(Component):
    source = "Assume exposed SP3 editing at 0.5/T with 0.5 U proxy SENP2."
    tagged: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    edit = cycle(rate=k * protease * tagged, per_cycle=[move(1, tagged, plain), form(1, sumo)])


class DhfrFootprint(BAF45Binding):
    source = "PMC2529347. Assume CCND1 SP3 1/(U T) binding and 2 T dwell for both forms and motor."


tagged = cell.stock(nucleus, "sumo1_sp3", U)
cyclin = cell.stock(nucleus, "ccnd1_promoter_h3ac_sumo1_sp3", U)
site = cell.stock(nucleus, "dhfr_sp3_site", U)
plain = cell.stock(nucleus, "dhfr_sp3", U)
bound = cell.stock(nucleus, "dhfr_sumo1_sp3", U)
held = cell.stock(nucleus, "dhfr_sumo1_sp3_chd3_nurd", U)
parts: tuple[Component, ...] = (
    Sp3Transfer(ligase=pias1, precursor=sp3.free, productive=tagged, loaded=charged, spent=free),
    Sp3Editing(tagged=tagged, plain=sp3.free, sumo=released, protease=senp2),
    sp3.CyclinSp3(free=tagged, vacant=sp3.sites.marked, bound=cyclin).named("sumo_sp3_ccnd1"),
    DhfrFootprint(scaffold=site, partner=sp3.free, assembled=plain).named("dhfr_sp3_plain"),
    DhfrFootprint(scaffold=site, partner=tagged, assembled=bound).named("dhfr_sp3_tagged"),
    DhfrFootprint(scaffold=bound, partner=assembled, assembled=held).named("dhfr_chd3"),
    Deacetylation(catalyst=held, substrate=acetylated, recovered=unmarked).named("dhfr_chd3_erase"),
    *(RemodelerAccess(pool=s).named("sp3_access_" + s.key.replace(".", "_")) for s in (tagged, site, bound)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, cyclin, site, plain, bound, held)}
