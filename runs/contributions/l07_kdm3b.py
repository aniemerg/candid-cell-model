"""Nuclear JMJD1B competes with KDM3A and SETDB enzymes for H3K9.

Q7LBC6 RHEA:60188 gives the overall two-carbon loss. PMID 29641999
supports H3K9me2 turnover in a hematopoietic context. Restrict to
K9 and assume me1 is released between oxidations by analogy to the
KDM3A model. No direct change of gene-specific transcription.

Move 0.5 U from free K9 to me2 at matched O2, then compare 0 and
0.5 U KDM3B. The first transfer decreases the high-affinity G9a probe
substrate, while the second frees K9 for SAGA. The two steps preserve
tail count and each lowers 2*me2 + me1 by one per formaldehyde formed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_saga import k9_free
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus


class Jmjd1b(Component):
    source = (
        "Borrow KDM2A 0.5/T and 1 U half-scales, sharing active sites "
        "equally between marks at equal abundance. Assume rapid exchange "
        "of O2 and carbon species, buffered Fe(II)."
    )
    enzyme: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    _scale = (activity * enzyme / (1 * U + di + mono)
              * keto / (1 * U + keto) * oxygen / (1 * U + oxygen))
    first = cycle(rate=_scale * di,
                  per_cycle=[move(1, di, mono), move(1, keto, succinate),
                             spend(1, oxygen), form(1, gas), form(1, released)],
                  publish_extent=True)
    second = cycle(rate=_scale * mono,
                   per_cycle=[move(1, mono, free), move(1, keto, succinate),
                              spend(1, oxygen), form(1, gas), form(1, released)],
                   publish_extent=True)


enzyme = cell.stock(nucleus, "active_kdm3b", U)
released = cell.stock(nucleus, "kdm3b_formaldehyde", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, released: 0 * U}
parts: tuple[Component, ...] = (
    Jmjd1b(enzyme=enzyme, di=me2, mono=me1, free=k9_free, oxygen=oxygen,
           keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, released=released),
    pt.synthesis(enzyme, 0 * U / T, source="Conditional nuclear JMJD1B pulse only."),
    pt.degradation(enzyme, 0.25 / T, source="Borrow KDM3A illustrative 4 T lifetime."),
)
