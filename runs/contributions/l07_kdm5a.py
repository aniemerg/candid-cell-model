"""PHD1 occupancy couples unmodified H3 to KDM5A turnover on other tails.

R-HSA-4754181 uses precursor K5. PMC5080983 Fig 4 supports enhanced
H3K4me3 turnover by KDM5A upon binding an unmodified H3 tail. Extend
the direction to me2 as a hypothesis. Assume one distinct effector
tail retained per engaged enzyme, excluding RBBP7 and K4 methylation.
Ignore high peptide inhibition and me1 removal by KDM5A in this pulse.
Do not extrapolate the construct rates to native chromatin.

At equal free KDM5A, me2 and me3 compare absent and 0.5 U RBBP7.
Follow PHD1 occupation, CHD1 competition and K4me1 available to LSD1.
Include bound in both enzyme and me0 inventories. Every oxidation
retains a K4 site, uses one oxygen and 2-oxoglutarate and releases
one succinate, CO2 and formaldehyde. Rapid exchange and buffered Fe(II).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kmt2a import me0, me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus


class Phd1Recognition(NucleosomeContact):
    source = "PMC5080983. Borrow reader 1/(U T) encounter and 2 T residence."


class Kdm5aLoss(Component):
    source = (
        "PMC5080983. Assume twofold activity with PHD1 occupied, equal "
        "encounters for me3 and me2 and shared 1 U half-scales. Borrow "
        "UTY 0.3/T effective capacity per free enzyme."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    _scale = (turnover * (free + gain * bound) / (1 * U + tri + di)
              * keto / (1 * U + keto) * oxygen / (1 * U + oxygen))
    first = cycle(rate=_scale * tri,
                  per_cycle=[move(1, tri, di), move(1, keto, succinate),
                             spend(1, oxygen), form(1, gas), form(1, released)],
                  publish_extent=True)
    second = cycle(rate=_scale * di,
                   per_cycle=[move(1, di, mono), move(1, keto, succinate),
                              spend(1, oxygen), form(1, gas), form(1, released)],
                   publish_extent=True)


free = cell.stock(nucleus, "active_kdm5a", U)
bound = cell.stock(nucleus, "kdm5a_phd1_h3k4me0", U)
released = cell.stock(nucleus, "kdm5a_formaldehyde", U)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, released: 0 * U}
parts: tuple[Component, ...] = (
    Phd1Recognition(reader=free, free=me0, bound=bound),
    Kdm5aLoss(free=free, bound=bound, tri=me3, di=me2, mono=me1, oxygen=oxygen,
              keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, released=released),
    RemodelerAccess(pool=free).named("kdm5a_access"),
    pt.synthesis(free, 0 * U / T, source="Optional nuclear KDM5A pulse."),
    pt.degradation(free, 0.25 / T, source="Borrow KDM6A 4 T mean free lifetime."),
)
