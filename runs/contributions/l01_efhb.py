"""Store-dependent EFHB exchange with SARAF at STIM1.

Q8N7U6, PMID 30481768 supports EFHB-dependent SARAF dissociation
and subsequent calcium-sensitive inactivation. PMID 24996186 supports
hexameric Orai1 and sixfold STIM1 contact symmetry. Count one whole
channel and a matched STIM1 assembly per conducting unit. Regulatory
proteins counted as functional sets with unresolved copies. Model
cytosolic EFHB only. Choose the l11_tmem64 noncardiac setting with
controlled ER loading and no competing cardiac pump during comparison.

Vary EFHB at fixed initial SARAF-STIM1 and ORAI1 and compare SERCA3
uptake. Count STIM1 across resting, exchanged and conducting forms.
Each exchange frees one SARAF set. Reset returns EFHB. Count bath,
cytosolic, ER and buffered calcium together. No voltage prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l11_tmem64 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StoreEntry(Component):
    source = (
        "Assume fixed volumes and low sensor abundance so calcium "
        "acts as a signal. Illustrative 0.5 U store and free half-scales, "
        "1 T unit encounters and 2 T open residence before reset. Lump "
        "SARAF return after channel release. Borrow TRPC1/C5 inward "
        "entry coefficient. Assume two exchanged-site uses per T."
    )
    store: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    efhb: Stock = reads_amount(U)
    saraf: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    exchanged: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(exchanged, capacity=limit * exchanged, grant=proportional)
    recruit = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(1 / (U * T), nonnegative=True)
    coupling = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    passage = parameter(0.15 / (U * T), nonnegative=True)
    _depletion = 0.5 * U / (0.5 * U + store)
    exchange = cycle(rate=recruit * efhb * resting * _depletion,
                     per_cycle=[move(1, resting, exchanged), spend(1, efhb), form(1, saraf)])
    reset = cycle(rate=recovery * exchanged * saraf * cyt / (0.5 * U + cyt),
                  per_cycle=[move(1, exchanged, resting), spend(1, saraf), form(1, efhb)])
    dock = cycle(rate=coupling * channel * exchanged * _depletion,
                 per_cycle=[move(1, exchanged, conducting), spend(1, channel)])
    close = cycle(rate=release * conducting, per_cycle=[move(1, conducting, exchanged), form(1, channel)])
    admit = flow(source=outside, target=cyt, rate=passage * conducting * outside, publish_total=True)


efhb, saraf, resting, exchanged, channel, conducting = (
    cell.stock(cytosol, name, U) for name in (
        "cytosolic_efhb_sets", "mobile_saraf_sets", "stim1_saraf_sets",
        "stim1_efhb_sets", "available_orai1_hexamers", "stim1_efhb_orai1",
    )
)
parts: tuple[Component, ...] = (
    StoreEntry(store=stored, cyt=calcium, outside=bath, efhb=efhb, saraf=saraf,
               resting=resting, exchanged=exchanged, channel=channel, conducting=conducting),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (efhb, saraf, resting, exchanged, channel, conducting)
}
