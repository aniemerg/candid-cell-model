"""PMID 9490724 MKBP binding and two- to threefold DMPK stimulation
on MBP in vitro. Transfer the lower ratio to an SR-accessible
muscle cohort as a sensitivity assumption. One accessible HSPB2
oligomer site per active DMPK dimer. No HSPB2 phosphorylation or
ATP requirement for association. Release restores basal activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dmpk import active, pentamer, marked, atp_c, adp_c
from runs.contributions.l12_dmpk_mypt1 import active as phosphatase, inhibited
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MkbpBinding(MatrixContact):
    source = "Assume reversible 1/(U T) capture and 2 T occupancy on the SR cytosolic face."


class SupportedDmpk(Component):
    source = (
        "Double existing 0.05/(U² T) activities. Retain the five "
        "ATP bookkeeping for full PLN pentamer marking and one "
        "ATP per MYPT1. Reuse existing product recovery routes."
    )
    kinase: Stock = reads_amount(U)
    pln: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    mypt: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * pln * atp,
                 per_cycle=[move(1, pln, phosphorylated), move(5, atp, adp)], publish_extent=True)
    inhibit = cycle(rate=activity * kinase * mypt * atp,
                    per_cycle=[move(1, mypt, inactive), move(1, atp, adp)], publish_extent=True)


sites = cell.stock(cytosol, "available_hspb2_sites", U)
bound = cell.stock(cytosol, "sr_dmpk_dimer_hspb2", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("free_sr_dmpk_access"),
    Access(pool=sites).named("free_hspb2_access"),
    MkbpBinding(receptor=active, matrix=sites, bound=bound),
    SupportedDmpk(kinase=bound, pln=pentamer, phosphorylated=marked, mypt=phosphatase,
                  inactive=inhibited, atp=atp_c, adp=adp_c),
    synthesis(sites, 0 * U / T, source="Optional muscle HSPB2 oligomer supply."),
    degradation(sites, 0.05 / T, source="Match free DMPK lifetime."),
)
# Compare SERCA uptake at fixed total kinase, counting two DMPK
# chains per bound state and five PLN chains per marked pentamer.
start: dict[Stock, Quantity] = {sites: 0 * U, bound: 0 * U}
