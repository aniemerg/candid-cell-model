"""Ligand-dependent PR-B repression at a compound response element.

Supply a small PR-B-responsive site cohort and vary the progesterone
sources HSD3B2 and HSD17B2. Compare induced RNA with or without PIAS3.
Each occupied or tagged site reserves one progesterone and one tracer
PR-B, with other promoter partners buffered. Include tagged sites in
the SUMO1 balance. Hormone can leave after SUMO editing.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ar_sumo import ArModification
from runs.contributions.l10_nr5a1 import pias3
from runs.contributions.l10_senp import senp1
from runs.contributions.l11_hsd3b2 import product as progesterone
from runs.nuclear_inventory import cell, nucleus


class ProgesteroneCapture(NucleosomeContact):
    source = (
        "PMID 22439847. Collapse nuclear access, ligand capture and "
        "site loading. Assume 1/(U T) association and 2 T residence "
        "as in l10_thra, without a measured hormone affinity."
    )


class PrbTag(ArModification):
    source = (
        "Reactome R-HSA-4341073. PMID 22439847 reports hormone-dependent "
        "PR-B Lys388 conjugation and reversible suppression of reporter "
        "synergy. Use shared SENP1 with effective unit-input transfer "
        "and editing hazards of 1 and 0.5 per T as in l10_ar_sumo."
    )


class PrbOutput(MNTTemplate):
    source = (
        "PMID 22439847. Restrict the synergistic increment to unmarked "
        "holo-PR-B at complex response elements. Supply up to 0.001 U "
        "from the background Pol II weight. No generic gene repression."
    )


waiting = cell.stock(nucleus, "prb_compound_site_sets", U)
occupied = cell.stock(nucleus, "progesterone_prb_site", U)
marked = cell.stock(nucleus, "sumo1_progesterone_prb_site", U)
rna = cell.stock(nucleus, "prb_synergy_reporter_rna", U)
parts: tuple[Component, ...] = (
    ProgesteroneCapture(reader=progesterone, free=waiting, bound=occupied),
    Access(pool=occupied).named("prb_site_access"),
    PrbTag(receptor=occupied, marked=marked, ligase=pias3, protease=senp1,
           donor=charged, spent=free, sumo=released),
    PrbOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=occupied, message=rna),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (waiting, occupied, marked, rna)}
