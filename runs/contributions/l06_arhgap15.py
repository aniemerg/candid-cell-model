"""Q53QZ3. At matched RAC1-GTP and ARHGAP15 supply vary competent
PAK1 and compare RAC1 reset with PAK1 left for its LIMK1 and MYPT1
marks. ARHGAP15 and PAK1 hold each other in a 1:1 complex that
silences both, so each held unit counts in both protein totals and
in neither active pool. Free GAP resets RAC1-GTP, keeps GDP on the
same RAC1 and releases one phosphate. The catalyst is retained.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_arhgap25 import RacGap, rac, inactive, phosphate_c
from runs.contributions.l01_bmp_pak import pak
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PakHold(TransContact):
    source = (
        "PMID 23760270 (Radu 2013, purified proteins and cultured "
        "human cells) the ARHGAP15 PH domain binds PAK1 and PAK2 and "
        "the complex inhibits both the GAP and the kinase. No affinity "
        "or rate is taken from it. Assumed: 1:1, complete inhibition "
        "of both while bound, 1/(U T) capture and 2 T residence as in "
        "the borrowed contact class. PAK phosphorylation of the GAP "
        "is reported there with no rate consequence assigned, so it "
        "is left out and not set to zero. Held PAK1 and held GAP are "
        "outside free turnover, an assumed protection."
    )


class FreeRacReset(RacGap):
    source = (
        "PMID 12650940 (Seoh 2003, in vitro and transfected cells) "
        "GAP activity specific for Rac1 in vitro, so Cdc42 and RhoA "
        "are excluded. Borrowed ARHGAP25 1/(U T) dilute coefficient per "
        "free GAP. The PH domain also places the GAP at membranes. "
        "That step is folded into this coefficient and not resolved."
    )


# Owned here: free and PAK1-held ARHGAP15. RAC1, PAK1 and phosphate
# keep their owners and policies (l01_pak3 share on RAC1-GTP,
# competent_pak1_access in l10_ppm1f).
free = cell.stock(cytosol, "available_arhgap15", U)
held = cell.stock(cytosol, "arhgap15_pak1", U)
parts: tuple[Component, ...] = (
    PakHold(receptor=free, sites=pak, occupied=held).named("l06_arhgap15_pak1_hold"),
    FreeRacReset(enzyme=free, on=rac, off=inactive, pi=phosphate_c).named("l06_arhgap15_rac1_reset"),
    Access(pool=free).named("l06_arhgap15_free_access"),
    synthesis(free, 0 * U / T, source="Optional ARHGAP15 supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Borrow free ARHGAP25 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
