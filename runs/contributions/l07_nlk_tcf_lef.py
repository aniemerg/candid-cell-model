"""R-HSA-4411365. NLK phosphorylation takes TCF7L2 and LEF1 off DNA.

Ishitani 2003 (PMID 12556497) reports that NLK phosphorylates
LEF-1 and TCF on two serine or threonine residues in the central
region, that phosphorylation of TCF-4 inhibits DNA binding by the
beta-catenin and TCF-4 complex, and that alanine replacement raises
LEF-1 activity and resists NLK. TAK1 lies upstream. Lv 2014 (PMID
23904219, A549 cells) finds more beta-catenin and TCF activity after
NLK knockdown. No rate, stoichiometric occupancy or phosphatase is
given.

NLK is new to the cell: active nuclear kinase, absent by default,
with an optional supply and one loss. It marks free unmodified
TCF7L2 of l10_pias4_sumo and free LEF1 of l05_lef1 with two
phosphates each, from two ATP. The catalyst is read and retained.
The marked forms are separate stocks that no promoter step accepts.
So marked TCF7L2 no longer occupies TBL Wnt sites, and the
beta-catenin recruited there and the MYC enhancer loop fall. It is
also out of reach of PIAS4, TNIK, SOX17 and RUNX3. Marked LEF1 no
longer loads the MITF promoter with beta-catenin. Beta-catenin
itself is untouched and stays available to its other partners.

A lumped phosphatase returns each marked factor with two phosphate.
Its identity is not given, so a slow fixed rate stands in and
absorbs it. Factors already on DNA are marked only after they leave
at their own rate, which understates eviction. Ubiquitin-dependent
loss of marked TCF and LEF, TCF7L1 and the buffered TCF of the
CCND1, AXIN2 and NKD2 footprints are not assigned.

Conditional on an active NLK pulse. Its activation by TAK1 and the
calcium branch is upstream and not represented. Compare TBL site
occupancy and MITF loading at matched beta-catenin with and without
NLK. Count two phosphates per marked factor, two ADP per marking
and two phosphate per reset. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_lef1 import lef
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_pias4_sumo import tcf
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CentralRegionMark(Component):
    source = (
        "PMID 12556497. Two phosphates per factor in one paired step. "
        "Borrow the CDK8 scale of l09_smad_linker, 0.5/(U² T) for a "
        "paired transfer at unit kinase, substrate and ATP, with rapid "
        "nuclear ATP exchange. Assume a 10 T mean life of the mark."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(2, atp, adp)], publish_extent=True)
    restore = cycle(rate=reset * marked,
                    per_cycle=[move(1, marked, substrate), form(2, pi)], publish_extent=True)


nlk, tcf_marked, lef_marked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "active_nlk", "tcf7l2_nlk_phospho", "lef1_nlk_phospho",
))
# TCF7L2, LEF1 and ATP each have one policy with their owners. NLK is
# read as a catalyst and drawn only by its loss. Each marked form is
# drawn only by its reset.
parts: tuple[Component, ...] = (
    synthesis(nlk, 0 * U / T, source="Optional active nuclear NLK pulse."),
    degradation(nlk, 0.1 / T, source="Assume a 10 T active lifetime, as for other nuclear kinase pulses."),
    CentralRegionMark(kinase=nlk, substrate=tcf, marked=tcf_marked, atp=atp_c, adp=adp_c,
                      pi=phosphate_c).named("l07b_nlk_tcf7l2_mark"),
    CentralRegionMark(kinase=nlk, substrate=lef, marked=lef_marked, atp=atp_c, adp=adp_c,
                      pi=phosphate_c).named("l07b_nlk_lef1_mark"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
