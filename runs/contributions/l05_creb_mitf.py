"""R-HSA-9824653 PMID 9700169 supports melanocyte MITF regulation
through the cAMP-responsive element. Use the existing nuclear pS133
pool without inferring a particular receptor input. Assume a competent
CREB1 homodimer with both chains marked and one CREBBP associated,
assembled on binding. The choice of one coactivator is illustrative.

At equal MITF promoter input vary the marked fraction and follow
productive RNA and CBP availability for HINT1 acetylation. Count one
occupied promoter, one CBP, two CREB1 and two retained phosphates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_foxd3 as pax, l05_mitf as m, l06_creb1 as creb
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CrebFootprint(Component):
    source = "Borrow PAX3 unit-input association, 2 T residence and occupied transcriptional weight."
    marked: Stock = reads_amount(U)
    partnered: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * marked * partnered * available,
                 per_cycle=[move(1, available, occupied), spend(1, marked), spend(1, partnered)], publish_extent=True)
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, available), form(1, marked), form(1, partnered)])


occupied = cell.stock(nucleus, "mitf_m_pcreb1_cbp", U)
parts: tuple[Component, ...] = (
    CrebFootprint(marked=creb.marked, partnered=creb.bound, available=pax.locus.available, occupied=occupied),
    Access(pool=creb.marked).named("creb1_ps133_access"),
    Access(pool=creb.bound).named("creb1_ps133_cbp_access"),
    pax.PaxOutput(site=occupied, active=m.ac.productive, opened=m.ac.opened, closed=m.ac.closed,
                  actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=pax.locus.rna).named("mitf_m_creb_output"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
