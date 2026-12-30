"""MAR05315, optional neuronal SLC6A15 pulse.

MAR05314. PMID 16185194 includes valine within the measured
substrate range. Assume the leucine scale and midpoint for valine.
Compare SLC25A44 delivery with changing proline. Count one valine
removed from bath for each delivered to the common BCAT pool.

MAR05316. Use the same branched-chain estimate for isoleucine
(PMID 16185194). Compare LAT3 backflux and IARS1 charging at
equal bath isoleucine and varying valine. Track both transport
modes in the bath balance. Only B0AT2 brings Na with isoleucine.

MAR05324. PMID 16185194 includes methionine. Use the same
100 µM estimate and 100 µM/U as for branched substrates.
Compare MAT2A SAM production at fixed methionine input as
leucine varies. Include one Na entering with each methionine.

Compare EPRS1 supply and Na pump load during a leucine pulse with
and without extracellular proline. Each B0AT2 uptake delivers one
Na per amino acid and leaves chloride available for SLC6A7.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_dus2 import valine
from runs.contributions.l05_lat3 import ile, outside_ile
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_prot import bath, free
from runs.contributions.l10_nak import sodium_out, sodium_in
from runs.contributions.l11_lat2 import leucine, outside_leu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalUptake(Component):
    source = (
        "PMID 16185194 mouse B0AT2 oocyte transport, apparent substrate "
        "midpoints 40-200 micromolar, 1 Na per proline without Cl. "
        "Transfer coupling to leucine and assume 100 micromolar for each "
        "in the human cohort. Use LAT2 100 micromolar/U leucine and PROT "
        "1 micromolar/U proline. Assume 1 U Na midpoint, 1/T turnover "
        "and an initial inward drive at permissive voltage."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    vo: Stock = reads_amount(U)
    vi: Stock = reads_amount(U)
    io: Stock = reads_amount(U)
    ii: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    mi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    kl = parameter(1 * U, within=(0.001, 1000))
    kp = parameter(100 * U, within=(0.001, 1000))
    _bound = turnover * carrier * no / (1 * U + no) / (1 + (lo + vo + io + mo) / kl + po / kp)
    val = cycle(rate=_bound * vo / kl, per_cycle=[move(1, vo, vi), move(1, no, ni)], publish_extent=True)
    ile = cycle(rate=_bound * io / kl, per_cycle=[move(1, io, ii), move(1, no, ni)], publish_extent=True)
    met = cycle(rate=_bound * mo / kl, per_cycle=[move(1, mo, mi), move(1, no, ni)], publish_extent=True)
    leu = cycle(rate=_bound * lo / kl, per_cycle=[move(1, lo, li), move(1, no, ni)], publish_extent=True)
    pro = cycle(rate=_bound * po / kp, per_cycle=[move(1, po, pi), move(1, no, ni)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc6a15", U)
# The facilitated LAT3 leg in l08b_lat3_valine draws this bath pool as
# well, and the Lat3Transfer class it instantiates carries the one
# allocation policy on it, with the same 2/T cap used across these
# files. No second policy belongs here.
outside_val = cell.stock(cytosol, "external_valine", U)
outside_met = cell.stock(cytosol, "external_methionine", U)
parts: tuple[Component, ...] = (
    NeuronalUptake(carrier=active, no=sodium_out, ni=sodium_in, lo=outside_leu, li=leucine, po=bath, pi=free,
                   vo=outside_val, vi=valine, io=outside_ile, ii=ile, mo=outside_met, mi=met).named("b0at2_neuronaluptake"),
    synthesis(active, 0 * U / T, source="Optional neuronal transporter pulse."),
    degradation(active, 0.1 / T, source="Borrow SLC6A7 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, outside_val: 0 * U, outside_met: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=outside_met).named("bl_l08_b0at2_outside_met_access"),
)
