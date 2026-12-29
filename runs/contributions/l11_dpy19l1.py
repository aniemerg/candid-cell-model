"""Q2PZI1 RHEA:77219. PMC5347603 CHO cells and mouse proteins
support DPY19L1 modification of the first two sites in an UNC5A
repeat and a role in receptor surface arrival. Assume one limiting
repeat in human UNC5A, ordered addition at both sites before ER
export, with other processing permissive. Omit the separate third
site and receptor signaling. Borrow the PIGB transfer scale and
assume dilute acceptors, buffered H+ and rapid Dol-P return.

Compare R-spondin secretion at fixed DPY19L3 input. UNC5A competes
for donor and coat. Count one mannose on the intermediate and two
on mature, exported and delivered receptor, with one carrier released
per transfer. Include loaded cargo in occupied coat capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copii as coat
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active, bare, mono, mature, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, name, U) for name in
    ("er_dpy19l1", "er_unc5a_bare", "er_unc5a_mono", "er_unc5a_di",
     "copii_unc5a", "outbound_unc5a", "golgi_unc5a", "surface_unc5a")
)
parts: tuple[Component, ...] = (
    MannoseTransfer(active=active, donor=donor, carrier=dol_p, target_site=bare,
                    product=mono).named("unc5a_first"),
    MannoseTransfer(active=active, donor=donor, carrier=dol_p, target_site=mono,
                    product=mature).named("unc5a_second"),
    coat.Budding(cargo=mature, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("unc5a_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("unc5a_delivery"),
    synthesis(active, 0.1 * U / T, source="Steady unit ER delivery."),
    degradation(active, 0.1 / T, source="Borrow DPY19L3 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, bare: 0 * U, mono: 0 * U, mature: 0 * U,
    loaded: 0 * U, outbound: 0 * U, golgi: 0 * U, surface: 0 * U,
}
