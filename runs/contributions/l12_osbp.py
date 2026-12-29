"""Sterol-responsive ER to Golgi contacts on the shared ARF1 trajectory.

CPX-489 1:1 VAPA-OSBP, Description and roster. PMID 16571669, CHO-K1
cells: VAP and OSBP support stimulation of CERT-dependent delivery and
sphingomyelin synthesis. Assume a sustained sterol signal, accessible
PI4P and contact competence proportional to active Golgi ARF1. Treat ARF1
as a localization cue without sequestering the pool used by coat pathways.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l11_arf1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CeramideDelivery(Component):
    source = (
        "CERT carries ceramide. OSBP stimulates only the additional route. "
        "Assume a 5 T basal transit and equal added rate at unit scaffold "
        "and ARF1 during the 2 T switch pulse. Pool Golgi leaflet access."
    )
    arf: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    basal = parameter(0.2 / (U * T), nonnegative=True)
    gain = parameter(1 / (U * U), nonnegative=True)
    deliver = flow(source=er, target=golgi, publish_total=True,
                   rate=basal * carrier * er * (1 + gain * arf * scaffold))


class GolgiSynthase(Component):
    source = (
        "SGMS1, EC 2.7.8.27. Transfer phosphocholine from Golgi PC to "
        "ceramide, leaving DAG. Assume forward flux at low substrate levels "
        "with 1 T conversion at 1 U enzyme and PC, faster than delivery."
    )
    enzyme: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(rate=activity * enzyme * cer * pc,
                    per_cycle=[move(1, cer, sm), move(1, pc, dag)], publish_extent=True)


# Membrane addresses encoded in stock names following l11_arf1. Golgi PC is
# distinct from lysosomal PC. No inter-organelle PC exchange in this pulse.
contact = cell.stock(cytosol, "er_vapa_osbp", U)
cert = cell.stock(cytosol, "cert_available", U)
er = cell.stock(cytosol, "er_ceramide", U)
golgi = cell.stock(cytosol, "golgi_ceramide", U)
sgms1 = cell.stock(cytosol, "golgi_sgms1", U)
pc = cell.stock(cytosol, "golgi_pc", U)
sm = cell.stock(cytosol, "golgi_sphingomyelin", U)
dag = cell.stock(cytosol, "golgi_dag", U)
delivery = CeramideDelivery(arf=active, scaffold=contact, carrier=cert, er=er, golgi=golgi)
synthase = GolgiSynthase(enzyme=sgms1, cer=golgi, pc=pc, sm=sm, dag=dag)
supply = synthesis(sgms1, 0.02 * U / T, source="Assumed steady delivery of mature Golgi enzyme.")
loss = degradation(sgms1, 0.02 / T, source="Assume 50 T replacement as for ATP10B.")
parts: tuple[Component, ...] = (delivery, synthase, supply, loss)
# Synthetic pulses with fixed reusable contact and carrier over the short interval.
start: dict[Stock, Quantity] = {
    contact: 1 * U, cert: 1 * U, sgms1: 1 * U, er: 1 * U, pc: 1 * U,
    golgi: 0 * U, sm: 0 * U, dag: 0 * U,
}
