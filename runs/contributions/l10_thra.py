"""Ligand-independent SUMO1 transfer followed by finite T3 capture.

Supply positive TREs occupied by THRA1. Contrast T3 absence with a
matched receptor and T3 pulse. Both can draw UBC9 before hormone
capture, but only the latter recruits CBP. Count one T3 in occupied
and coactivated complexes and one SUMO1 in all post-transfer states.
Reverse T3 in l01_dio3 is a distinct molecule.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.acetylation import crebbp
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_thrb import ThrbTransfer, ThrbCoactivation
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ThraTransfer(ThrbTransfer):
    source = (
        "Reactome R-HSA-4719447 specifies PIAS2-2. PMID 22930759 "
        "reports ligand-independent transfer for TRalpha in contrast "
        "to TRbeta. Model one tag per TRE-bound THRA1 before T3 arrival. "
        "Borrow THRB's illustrative 1 U/T transfer at unit stocks."
    )


class ThyroidOccupancy(NucleosomeContact):
    source = (
        "PMID 22930759. Follow the SUMO-first cohort only, assuming "
        "1/(U T) T3 association, 2 T mean residence and no ligand "
        "release until CBP leaves. No unmarked competitor in this pulse."
    )


class ThraRecruitment(ThrbCoactivation):
    source = "PMID 22930759. Assume THRB-like CBP exchange after T3 binding."


pias2b = cell.stock(nucleus, "active_pias2_isoform_2", U)
t3 = cell.stock(nucleus, "triiodothyronine", U)
waiting = cell.stock(nucleus, "positive_tre_thra1", U)
marked = cell.stock(nucleus, "positive_tre_sumo1_thra1", U)
occupied = cell.stock(nucleus, "positive_tre_t3_sumo1_thra1", U)
active = cell.stock(nucleus, "positive_tre_t3_sumo1_thra1_cbp", U)
parts: tuple[Component, ...] = (
    ThraTransfer(receptor=waiting, tagged=marked, ligase=pias2b, donor=charged, discharged=free),
    ThyroidOccupancy(reader=t3, free=marked, bound=occupied),
    ThraRecruitment(reader=crebbp, free=occupied, bound=active),
    Access(pool=occupied).named("thra1_t3_access"),
    synthesis(pias2b, 0.1 * U / T, source="Borrow unit PIAS1 maintenance supply."),
    degradation(pias2b, 0.1 / T, source="Assume 10 T mean lifetime like PIAS1."),
)
start: dict[Stock, Quantity] = {
    pias2b: 1 * U, t3: 0 * U, waiting: 0 * U, marked: 0 * U, occupied: 0 * U, active: 0 * U,
}
