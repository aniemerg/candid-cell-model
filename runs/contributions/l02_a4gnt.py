"""R-HSA-5694487. PMID 10430883 soluble human A4GNT preferred
galactosylated core 2 and could modify both terminal Gal residues.
First extend the GCNT1 product's beta1,6-linked GlcNAc using shared
B4GALT1. Count two Gal ends on each resulting mucin site. Select a
gastric gland cohort by supplying A4GNT. No mucin isoform preference.

Assume equal end accessibility and pool them without imposing order.
Each backbone costs one UDP-Gal, then at most two UDP-GlcNAc, with
one UDP returned per transfer. Compare MGAT5 and lactose donor use.
The additional backbone tally tracks sites independently of caps.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_st3gal1 import core2
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_lactose import free, gal
from runs.protein_turnover import degradation, synthesis


class GastricMucinEnds(Component):
    source = (
        "PMID 10430883. Assume 1/(U² T) transfer coefficients as "
        "for shared B4GALT1 on accessible termini. Metals buffered."
    )
    galt: Stock = reads_amount(U)
    gnt: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    extend = parameter(1 / (U * U * T), nonnegative=True)
    cap = parameter(1 / (U * U * T), nonnegative=True)
    branch = cycle(rate=extend * galt * core * gal,
                   per_cycle=[move(1, core, backbone), move(1, gal, udp), form(2, ends)],
                   publish_extent=True)
    modify = cycle(rate=cap * gnt * glcnac * ends,
                   per_cycle=[move(1, glcnac, udp), move(1, ends, capped)], publish_extent=True)


active, backbone, ends, capped = states = tuple(
    golgi_stock(name) for name in ("active_a4gnt", "galactosylated_core2",
                                  "core2_terminal_gal", "core2_alpha4_glcnac")
)
parts: tuple[Component, ...] = (
    GastricMucinEnds(galt=free, gnt=active, core=core2, gal=gal, glcnac=lumen, udp=udp,
                     backbone=backbone, ends=ends, capped=capped),
    synthesis(active, 0 * U / T, source="Optional gastric A4GNT pulse."),
    degradation(active, 0.05 / T, source="Borrow B4GALT1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
