"""Q9H2D6. PLK1 phosphorylation localizes Tara to the centrosome.

PMID 22820163 supports Thr457-dependent centrosomal localization
during mitosis in HeLa cells. Select the mobile active PLK1 cohort
after envelope breakdown. Pool transfer and rapid localization into
one event. Assume that localized Tara is inaccessible to HECTD3 and
ACTB contacts until reset. This isolates spatial redistribution and
does not infer a direct effect on ubiquitin ligase affinity.

At fixed untagged Tara vary Gravin capture and compare protected
filament and proteasome occupancy. Include localized once alongside
free Tara, filament-bound, all tagged stages, processing and peptide
equivalents. One ATP-derived phosphate per localized Tara.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import free, atp_c, adp_c
from runs.contributions.l09_hectd3 import stages
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TaraRelocation(Component):
    source = (
        "Assume 1/T maximal turnover per available PLK1, unit ATP "
        "and substrate midpoints and 4 T local dwell before a pooled "
        "phosphatase releases phosphate and mobile Tara. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=turnover * kinase * mobile / (1 * U + mobile) * atp / (1 * U + atp),
                    per_cycle=[move(1, mobile, resident), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=release * resident, per_cycle=[move(1, resident, mobile), form(1, pi)])


resident = cell.stock(cytosol, "centrosomal_tara_pt457", U)
parts: tuple[Component, ...] = (
    TaraRelocation(kinase=free, mobile=stages[0], resident=resident,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {resident: 0 * U}
