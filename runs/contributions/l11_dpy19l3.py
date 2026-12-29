"""Q6ZPD9 RHEA:77219. PMID 26764097 human R-spondin 1 mass
spectrometry indicates DPY19L3 selects one of two sites. Assume the
other site already modified, with the last C-mannose licensing export
of this cohort. Reuse ER donor and Dol-P return alongside PIGB, with
the same illustrative unit activity and buffered protons. No inference
about secretion efficiency of partly modified protein or Wnt response.

Compare PIGB extent and ARSI arrival as active DPY19L3 varies at fixed
precursor input. Each exported protein holds one additional mannose.
Count coated intermediates in cargo and available coat balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RspoSecretion(Component):
    source = "Borrow the 2 T mean post-Golgi secretion delay of ARSI."
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    release = flow(source=golgi, target=outside, rate=transit * golgi, publish_total=True)


active, precursor, mature, loaded, outbound, golgi, outside = (
    cell.stock(cytosol, label, U) for label in
    ("er_dpy19l3", "er_rspo1_mono_c_man", "er_rspo1_di_c_man",
     "copii_rspo1", "outbound_rspo1", "golgi_rspo1", "external_rspo1")
)
parts: tuple[Component, ...] = (
    MannoseTransfer(active=active, donor=donor, carrier=dol_p, target_site=precursor,
                    product=mature).named("dpy19l3_c_mannose"),
    coat.Budding(cargo=mature, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("rspo1_export"),
    RspoSecretion(golgi=golgi, outside=outside),
    synthesis(active, 0.1 * U / T, source="Steady ER supply at 1 U."),
    degradation(active, 0.1 / T, source="Borrow TMEM260 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, mature: 0 * U, loaded: 0 * U,
    outbound: 0 * U, golgi: 0 * U, outside: 0 * U,
}
