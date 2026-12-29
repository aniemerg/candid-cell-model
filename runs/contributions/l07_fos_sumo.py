"""Resolve SUMO2 at c-Fos K265 on the nuclear c-Fos:c-Jun dimer.

PMID 16055710 (direct AP-1 study, distinct from the feed citation)
supports K265 and reduced transactivation. Select SUMO2. SAE1 acts
in E1 with UBA2 upstream of charged UBC9 in l10_sumo2. No second
E1, assigned E3 or direct SAE1 transfer. Hepatocyte SAE1 totals
cannot set assembled E1 in this context. Use reversible tagging
of free dimers. Assume that dissociation follows tag removal.

PMID 17146436 supports serum-responsive CCND1 transactivation via
TCF and beta-catenin. Assume buffered TCF and one productive assembly
per TAF1-acetylated footprint, excluding other modeled occupants
as an allocation rule. Hold DNA recruitment equal and halve output
for the SUMO state, extrapolating direction only. Supply 0.001 U
CCND1 sites and compare low to high SUMO2 at matched newly made FOS.
Follow shared eIF4E-dependent export and cyclin translation. Count
one JUN and FOS in every pair, one SUMO2 in either modified state,
one beta-catenin and promoter per engaged footprint.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_brf1_binding as fos, l04_hhex as cc, l09_taf1 as locus
from runs.contributions import l10_sumo2 as two, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_chd8 import beta
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_cop1 import client as jun
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class FosEntry(Component):
    source = "Assume rapid c-Fos nuclear delivery with 1 T mean transit."
    incoming: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    enter = flow(source=incoming, target=free, rate=rate * incoming)


class FosTag(DNMT1Conjugation):
    source = "PMID 16055710. Borrow 1/(U T) UBC9 transfer from DNMT1."


class FosEdit(Sin3aReset):
    source = "Assume generic SENP6 access at 1/(U T) as for RXRalpha."


class FosCompletion(MNTTemplate):
    source = "Assume rapid processing, 0.5 relative output on tagging and no binding change."
    weight = parameter(1, within=(0, 1))
    transcribe = flow(
        source=external("implicit_nucleotides"), target=MNTTemplate.message,
        rate=weight * ac.elongation.turnover * MNTTemplate.productive * MNTTemplate.available
        / (MNTTemplate.actb + MNTTemplate.aldh2 + 1 * U), publish_total=True,
    )


free, pair, tagged, template, normal, reduced = (
    cell.stock(nucleus, name, U) for name in (
        "free_c_fos", "c_fos_jun", "sumo2_fos_k265_jun", "ccnd1_h3ac_ctnnb1",
        "ccnd1_h3ac_ctnnb1_fos_jun", "ccnd1_h3ac_ctnnb1_sumo2_fos_jun",
    )
)
parts: tuple[Component, ...] = (
    FosEntry(incoming=fos.protein, free=free),
    degradation(free, 0.25 / T, source="Assume 4 T transient residence of free nuclear FOS."),
    NucleosomeContact(reader=jun, free=free, bound=pair).named("fos_jun_pair"),
    FosTag(loaded=two.charged, spent=two.free, reader=pair, modified=tagged),
    FosEdit(protease=two.senp6, tagged=tagged, plain=pair, sumo=two.mature),
    NucleosomeContact(reader=beta, free=locus.marked, bound=template).named("ccnd1_beta"),
    *(RemodelerAccess(pool=s).named("fos_access_" + label) for label, s in
      (("free", free), ("pair", pair), ("tagged", tagged), ("template", template))),
)
for label, factor, occupied, weight in (("plain", pair, normal, 1), ("sumo2", tagged, reduced, 0.5)):
    parts += (
        NucleosomeContact(reader=factor, free=template, bound=occupied).named("ccnd1_ap1_" + label),
        FosCompletion(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=occupied, message=cc.incoming, weight=weight).named("ccnd1_fos_" + label),
    )
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, tagged, template, normal, reduced)}
