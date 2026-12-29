"""Hepatic PLP-loaded SDS shares a site across serine and threonine.

At matched enzyme, compare increasing Thr input against serine-derived
pyruvate and YRDC donor production. Both extents generate ammonium.
The C3 and C4 backbones remain distinct. Keep SDSL's existing minor
branch separate and omit water and proton exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_yrdc import thr
from runs.contributions.l06_asct1 import serine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticDeamination(Component):
    source = (
        "P20132 RHEA:19169, PMID 16580895 hepatic and related isoform "
        "comparison. Use P20132's annotated Ser and Thr apparent Km "
        "67.3 and 57 mM at a local 1 mM/U. Keep 23 mM Ser from PMID "
        "18342636 as an alternative, not a pooled constant. No matched "
        "intracellular conditions assumed. Assume competitive substrates "
        "and equal 13.46/T turnover, giving dilute Ser efficiency twice "
        "the illustrative l08_sdsl value. Count active sites, not dimers."
    )
    enzyme: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    thr: Stock = reads_amount(U)
    c3: Stock = reads_amount(U)
    c4: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    ks = parameter(67.3 * U, within=(0.001 * U, 1000 * U))
    kt = parameter(57 * U, within=(0.001 * U, 1000 * U))
    turnover = parameter(13.46 / T, nonnegative=True)
    _scale = turnover * enzyme / (1 + ser / ks + thr / kt)
    serine_loss = cycle(rate=_scale * ser / ks,
                        per_cycle=[move(1, ser, c3), form(1, nitrogen)], publish_extent=True)
    threonine_loss = cycle(rate=_scale * thr / kt,
                           per_cycle=[move(1, thr, c4), form(1, nitrogen)], publish_extent=True)


sds = cell.stock(cytosol, "active_sds_plp_sites", U)
ketobutyrate = cell.stock(cytosol, "two_oxobutanoate", U)
reaction = HepaticDeamination(enzyme=sds, ser=serine, thr=thr, c3=pyruvate,
                              c4=ketobutyrate, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    reaction, Access(pool=thr).named("cytosolic_thr_access"),
    synthesis(sds, 0 * U / T, source="Supply a hepatic cohort only in the matched comparison."),
    degradation(sds, 0.02 / T, source="Borrow SDSL mean lifetime of 50 T."),
)
start: dict[Stock, Quantity] = {sds: 0 * U, ketobutyrate: 0 * U}
