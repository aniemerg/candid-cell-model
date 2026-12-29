"""FOXO3 on the CAV1 promoter restrains the ligated EGFR dimer.

R-HSA-9624976. PMID 15458387 (FOXO induction or overexpression,
ChIP and promoter reporter) found raised caveolin-1 mRNA and
protein, direct promoter contact, and EGF signalling attenuated
partly through caveolin-1. Its abstract gives no element count,
fold change or time course. Select FOXO3, the existing nuclear
stock. FOXO1 has no stock here and is unknown, not zero. Use one
effective footprint per template. FOXO-independent CAV1 expression
is not represented, so this cohort is the FOXO-dependent share.

PMID 9374534 (in vitro, scaffolding-domain peptides) found
caveolin-1 binding the EGFR kinase domain and inhibiting
autophosphorylation. Represent that as reversible holding of the
EGF:EGFR dimer before phosphotransfer. One caveolin site equivalent
per dimer is assumed. Oligomer size and contact stoichiometry are
unresolved. All rates are borrowed unit-scale values.

Compare nuclear FOXO3 retained or exported with YWHAZ at matched
EGF. Follow CAV1 message, ribosome use, membrane caveolin and the
dimer left for Tyr1045 exposure and GRB2-SOS1 docking. A held dimer
keeps two ligands and two chains and spends no ATP. Count one FOXO3
per occupied template and one protein per completed translation.
Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_egf import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Foxo3Site(PromoterBinding):
    source = (
        "PMID 15458387 ChIP. Borrow open chromatin gating, 1 T association "
        "at unit factor and 2 T residence. No measured affinity."
    )


class Cav1Output(MNTTemplate):
    source = "PMID 15458387 for direction only. Borrow the small Pol II completion share and rapid export."


class Cav1Hold(SkaPairing):
    source = (
        "PMID 9374534. Assume 1 T encounter at unit caveolin and 2 T residence. "
        "The held dimer is kinase-silent and returns intact with its caveolin site."
    )


site, occupied = (cell.stock(nucleus, key, U) for key in ("cav1_promoter", "cav1_foxo3"))
message, inactive, engaged, cav1, held = (
    cell.stock(cytosol, key, U) for key in (
        "cav1_mrna", "cav1_inactive_mrna", "cav1_ribosomes",
        "plasma_membrane_cav1", "cav1_held_egf_egfr_dimer",
    )
)
parts: tuple[Component, ...] = (
    Foxo3Site(free=foxo3, vacant=site, bound=occupied, opened=ac.opened,
              closed=ac.closed).named("l07_cav1_foxo3_contact"),
    Cav1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l07_cav1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_cav1_decay"),
    # Translation lumps ER insertion, oligomer assembly and delivery to the surface.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=cav1).named("l07_translate_cav1"),
    degradation(cav1, 0.05 / T, source="Assume 20 T free membrane lifetime. No hours/T map."),
    Access(pool=cav1).named("l07_cav1_access"),
    Cav1Hold(first=pair, second=cav1, pair=held).named("l07_cav1_egfr_hold"),
)
# Borrow the 0.001 U template weight of other single promoters. Caveolin starts absent.
start: dict[Stock, Quantity] = {
    site: 0.001 * U,
    **{s: 0 * U for s in (occupied, message, inactive, engaged, cav1, held)},
}
