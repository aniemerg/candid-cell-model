"""NEK2-dependent HEC1 phosphorylation in the unengaged KMN cohort.

P51955 RHEA:17989, PMC3183014 reports Ser165-dependent kinetochore
MAD1/2 localization. Assume one effective HEC1 per KMN. Use the
cytosolic mitotic ledger after nuclear envelope breakdown. Retain
KNL1 and dynactin while marked. Assume phosphate removal on engagement,
with the original attachment rate, rapid phosphatase action and no
specific assignment of the phosphatase.

Compare NEK2 pulses at equal sites and MAD1 template. Assume twice
the effective recruitment weight for marked sites. If x is unmodified
and y twice the modified amount, the existing occupancy x/(K+x)
needs just K*y/((K+x)*(K+x+y)) more to equal (x+y)/(K+x+y).
Thus one shared template capacity drives both routes to MAD2:CDC20.
Count marked KMN once among unengaged sites and one ATP per mark.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_knl as kin, l08_mad1l1 as mad
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Hec1Mark(Component):
    source = "PMC3183014. Assume 1 T per modification at unit kinase and ATP, as for KMN engagement."
    enzyme: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(rate=activity * enzyme * unmarked * atp,
                          per_cycle=[move(1, unmarked, marked), move(1, atp, adp)], publish_extent=True)
    attach = cycle(rate=kin.capture.engagement * marked,
                   per_cycle=[move(1, marked, attached), form(1, motor), form(1, pi)])


class MadIncrement(Component):
    source = "PMC3183014. Direction only. Gain 1 restores the existing per-site weight."
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cdc: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    _base = mad.route.half + unmarked
    _extra = mad.route.half * gain * marked / _base / (_base + gain * marked)
    signal = cycle(rate=mad.route.activity * template * _extra * substrate * cdc,
                   per_cycle=[move(1, substrate, pair), spend(1, cdc)], publish_extent=True)


nek2 = cell.stock(cytosol, "mitotic_active_nek2", U)
marked = cell.stock(cytosol, "kmn_hec1_s165p", U)
start: dict[Stock, Quantity] = {nek2: 0 * U, marked: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(nek2, 0 * U / T, source="Optional active mitotic cohort."),
    degradation(nek2, 0.1 / T, source="Borrow MAD1 template lifetime."),
    RemodelerAccess(pool=kin.kmn).named("unengaged_kmn_access"),
    Hec1Mark(enzyme=nek2, unmarked=kin.kmn, marked=marked, attached=kin.attached,
             motor=kin.dynactin, atp=atp_c, adp=adp_c, pi=phosphate_c),
    MadIncrement(unmarked=kin.kmn, marked=marked, template=mad.template,
                 substrate=mad.substrate, cdc=mad.cdc20, pair=mad.pair),
)
