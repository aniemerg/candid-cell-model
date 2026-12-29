"""SUMO1-sensitive FXR induction of SHP in the hepatic LRH-1 branch.

Supply 0.001 U of ligand-activated FXR/RXR at NR0B2 sites with free
LRH-1. Compare SHP translation and CYP7A1 supply with and without
transfer. The marked sites retain one SUMO1 through this pulse. Count
the heterodimer in both SHP and LRH-1 balances. Bile acid input is
implicit in the loaded cohort. No closed enterohepatic circuit assumed.
l10_fxr_p160 can also load and unload this cohort from free partners.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nr3c1 import GrTransfer
from runs.contributions.l10_nr5a2 import lrh1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class FxrTransfer(GrTransfer):
    source = (
        "Reactome R-HSA-4755419 black box. PMID 23546875 supports "
        "SUMO1-dependent repression of FXR/RXRalpha activation of SHP "
        "in HepG2 cells. Assume one effective transfer from UBC9 "
        "with GR-like 1/(U T) rate and no explicit E3 assignment."
    )


class ShpTemplate(MNTTemplate):
    source = (
        "PMID 23546875. Limit the inducible Pol II share to unmarked "
        "FXR sites, an upper bound on repression. Fold export into arrival."
    )


class ShpMask(NucleosomeContact):
    source = (
        "PMID 11030331 supports SHP-LRH-1 heterodimer repression of "
        "CYP7A1. Use 1/(U T) association and a 2 T residence. Assume "
        "other inputs to SHP transcription fixed over this comparison."
    )


active = cell.stock(nucleus, "nr0b2_fxr_rxra", U)
marked = cell.stock(nucleus, "nr0b2_sumo1_fxr_rxra", U)
message = cell.stock(cytosol, "nr0b2_mrna", U)
inactive = cell.stock(cytosol, "inactive_nr0b2_mrna", U)
engaged = cell.stock(cytosol, "nr0b2_ribosomes", U)
shp = cell.stock(nucleus, "available_nr0b2", U)
pair = cell.stock(nucleus, "nr0b2_nr5a2", U)
parts: tuple[Component, ...] = (
    FxrTransfer(receptor=active, tagged=marked, donor=charged, spent=free),
    # SUMO transfer and l10_fxr_p160 unloading both draw on unmarked sites.
    Access(pool=active).named("nr0b2_fxr_rxra_access"),
    ShpTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("nr0b2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=shp).named("nr0b2_translation"),
    degradation(shp, 0.1 / T, source="Assume fast import and 10 T free nuclear lifetime."),
    Access(pool=shp).named("nr0b2_access"),
    Access(pool=lrh1).named("nr5a2_access"),
    ShpMask(reader=shp, free=lrh1, bound=pair),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, marked, message, inactive, engaged, shp, pair)}
