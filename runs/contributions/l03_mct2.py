"""O60669 RHEA:64720. Conditional surface MCT2 expression.

PMID 9786900 human pyruvate uptake apparent Km 25 micromolar.
Use 0.025 U at an assumed 1 mM/U and borrow 0.5 mM lactate from
the transport comparison in PMID 31719150. Kinetic scales are
specific to this synthetic reference, with no inference of absolute
flux. Pyruvate competes with SMCT1 for uptake, enters LDH or crosses
the mitochondrial membrane through MPC. Both sides also feed MCT4.

PMID 32415067 (Zhang et al. 2020, human MCT2, cryo-EM and transport
assays; abstract read, figures not re-read) finds that MCT2 pyruvate
transport depends steeply on substrate concentration, turning on like
a switch, and attributes this to strong cooperativity between the two
protomers of the MCT2 dimer. The single-site law below rose
hyperbolically from zero, so at low pyruvate it overstated uptake.
The cooperative factor added here keeps the measured midpoints and
makes the low-load response second order. With coupling at zero the
original law returns, which is the comparison to run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_mct1 import h_in, h_out, outside
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l11_smct1 import outside as bath_pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HighAffinitySymport(Component):
    source = (
        "Assume symmetric 1:1 H+ cotransport as for MCT1 with rapid "
        "proton binding and equal accessible volumes. At unit proton "
        "pools on both sides, no competing carbon and empty receiver, "
        "the denominator has three unliganded terms. Multiply cargo "
        "weights by three to reproduce the reference uptake midpoints. "
        "Cooperativity: PMID 32415067 reports the steep dependence and "
        "the dimer interface but no Hill coefficient or switch midpoint. "
        "Assume the strict case, that a protomer moves cargo only while "
        "the partner protomer of the dimer is also loaded on the same "
        "side, which needs no midpoint beyond the two already measured "
        "and makes the low-load response second order in cargo. Lactate "
        "and pyruvate are taken as equally able to load the partner."
    )
    carrier: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    kp = parameter(0.025 * U, within=(0.001, 1000))
    kl = parameter(0.5 * U, within=(0.001, 1000))
    _in = 3 * hi * (li / kl + pi / kp)
    _out = 3 * ho * (lo / kl + po / kp)
    _rate = turnover * carrier * 3 / (1 * U + hi + ho + _in + _out)
    # Set coupling to 0 for the earlier independent-site law.
    coupling = parameter(1, within=(0, 1))
    _loaded_out = (lo / kl + po / kp) / (1 + lo / kl + po / kp)
    _loaded_in = (li / kl + pi / kp) / (1 + li / kl + pi / kp)
    _partner_out = 1 - coupling + coupling * _loaded_out
    _partner_in = 1 - coupling + coupling * _loaded_in
    uptake = cycle(rate=_rate * ho * po / kp * _partner_out,
                   per_cycle=[move(1, ho, hi), move(1, po, pi)], publish_extent=True)
    release = cycle(rate=_rate * hi * pi / kp * _partner_in,
                    per_cycle=[move(1, hi, ho), move(1, pi, po)], publish_extent=True)
    import_lactate = cycle(rate=_rate * ho * lo / kl * _partner_out,
                           per_cycle=[move(1, ho, hi), move(1, lo, li)], publish_extent=True)
    export_lactate = cycle(rate=_rate * hi * li / kl * _partner_in,
                           per_cycle=[move(1, hi, ho), move(1, li, lo)], publish_extent=True)


message = cell.stock(cytosol, "slc16a7_mrna", U)
engaged = cell.stock(cytosol, "slc16a7_ribosomes", U)
active = cell.stock(cytosol, "surface_mct2_sites", U)
# Count transport sites. Assume rapid association and sufficient ancillary protein.
delivery = tr.Translation(message=message, free=tr.free, engaged=engaged,
                          product=active).named("translate_slc16a7")
transport = HighAffinitySymport(carrier=active, hi=h_in, ho=h_out, li=lactate, lo=outside,
                                 pi=pyruvate, po=bath_pyruvate)
parts: tuple[Component, ...] = (
    delivery, transport,
    degradation(active, 0.1 / T, source="Borrow MCT1 surface lifetime of 10 T."),
)
# Illustrative: express SLC16A7 and compare cytosolic pyruvate, LDH
# turnover and MPC entry at a low and a high bath pyruvate load, with
# transport.coupling at 1 and at 0. No new stock and no new policy:
# protons, lactate and both pyruvate pools keep their owners.
# Implemented, not executed.
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, active: 0 * U}
