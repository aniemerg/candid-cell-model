"""Neuronal recycling endosome pulse with competing PS and PE.

At fixed lumenal PS compare bound EHD1 with varying PE during an
ATP8A2 pulse. Include ATP11B and ATP8A1 contributions. Count PS
across leaflets and PE across leaflets plus BLTP3B export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_bltp3b import endosome
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_atp11b import exposed_ps, pe, ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalFlip(Component):
    source = (
        "Q9NTI2 PMID 21454556 ATP8A2-CDC50A lipid transport. PMID "
        "25595798 supports recycling endosome function. PMC6050252 "
        "Table 2 gives purified ATP8A2 activation scales 38 and 371 "
        "micromolar PS and PE and ATP Km 704 micromolar. Borrow 1 mM/U "
        "assay equivalent from ATP8A1. Approximate competing occupancy "
        "using activation constants. Scale PE by 67/160 ATPase maxima "
        "ratio, uncertain given 80-160 micromol/min/mg PS range. Assume "
        "PS maximum 1/T per complex, one ATP per flip and buffered water "
        "and protons. Divide PE above two pools/T as for lumenal PS."
    )
    pump: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    ethanolamine: Stock = reads_amount(U)
    outer_ps: Stock = reads_amount(U)
    outer_pe: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ethanolamine, capacity=limit * ethanolamine, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    _ps = serine / (0.038 * U)
    _pe = ethanolamine / (0.371 * U)
    _rate = turnover * pump * atp / (atp + 0.704 * U) / (1 + _ps + _pe)
    flip_ps = cycle(rate=_rate * _ps,
                    per_cycle=[move(1, serine, outer_ps), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)
    flip_pe = cycle(rate=_rate * _pe * (67 / 160),
                    per_cycle=[move(1, ethanolamine, outer_pe), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


active = cell.stock(cytosol, "endosomal_atp8a2_cdc50a", U)
parts: tuple[Component, ...] = (
    NeuronalFlip(pump=active, serine=ps, ethanolamine=pe, outer_ps=exposed_ps,
                 outer_pe=endosome, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional preassembled endosomal cohort."),
    degradation(active, 0.1 / T, source="Borrow illustrative ATP11B lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
