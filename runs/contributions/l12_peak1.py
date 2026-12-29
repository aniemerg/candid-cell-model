"""PMID 35687021, epithelial cells. Src phosphorylates PEAK1 Tyr635,
permitting TNS3 SH2 binding and indirect beta1 recruitment. Use the
alpha5-beta1 subset scenario for l01_tns4. Model PEAK1 as a scaffold.
Test the existing MET-responsive FAK/Src fraction as one conditional
source of Src activity, without assuming MET is normally required.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tns4 import linked
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_met_pxn import enzyme, marked, reaction
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TensinRecruitment(Component):
    source = (
        "Borrow MET relay transfer and receptor occupancy from paxillin "
        "in the dilute regime. Assume the phosphate persists. Capture "
        "one scaffold per linked TNS3 with its existing unit encounter "
        "and escape times. Assume PEAK1 must depart before tail release "
        "as a limiting case of ordered disassembly."
    )
    src: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(contact, capacity=limit * contact, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    write = cycle(rate=reaction.activity * src * met * atp * scaffold / (reaction.half + met),
                  per_cycle=[move(1, scaffold, modified), move(1, atp, adp)], publish_extent=True)
    recruit = cycle(rate=association * modified * contact,
                    per_cycle=[move(1, contact, occupied), spend(1, modified)], publish_extent=True)
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, contact), form(1, modified)])


free = cell.stock(cytosol, "available_peak1", U)
phospho = cell.stock(cytosol, "peak1_py635", U)
bound = cell.stock(cytosol, "beta1_tns3_peak1_py635", U)
parts: tuple[Component, ...] = (
    TensinRecruitment(src=enzyme, met=marked, scaffold=free, modified=phospho,
                      contact=linked, occupied=bound, atp=atp_c, adp=adp_c),
    # PRAG1 in l02_prag1_peak1 also draws on the free scaffold pool.
    Access(pool=free).named("available_peak1_access"),
)
# Vary PEAK1 at fixed MET and compare TNS4 capture. Count bound in
# beta1, TNS3 and phospho-PEAK1 totals. Actin remains nondepleting.
start: dict[Stock, Quantity] = {free: 0 * U, phospho: 0 * U, bound: 0 * U}
