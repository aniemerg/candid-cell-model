"""R-HSA-381309. FABP4 brings a fatty acid to PPARG:RXRA and p300 replaces NCOR1.

Tan 2002 (PMID 12077340) reports that adipocyte FABP relocates to
the nucleus with a PPARgamma ligand, interacts directly with
PPARgamma and enhances its activity by targeting ligand to it.
Gelman 1999 (PMID 10075656, transfection and binding) finds p300
and CBP bound to the PPARgamma2 DEF region only with ligand. Guan
2005 (PMID 15681609, adipocytes) has corepressors leaving the
glycerol kinase gene and coactivators arriving under agonist. No
affinity, rate or fold is taken from these abstracts.

l07_pparg_gk_ncor1 left the glycerol kinase element with an NCOR1
dock and no ligand. Add the ligand route the event names. FABP4 is
new to the cell: a cytosolic carrier, absent by default, with one
loss here. Its zero-rate optional supply was replaced by the
translation of the PPARgamma-driven FABP4 message in
l07_fabp4_pparg, which now owns the carrier's source; the loss and
the apo policy stay here. It takes one free oleate, the
lipolysis product of l01_lipe, and the loaded carrier shuttles to
the nucleus. There it hands the acid to a pair on the element
while one free p300 of l07_auts2 docks. If NCOR1 was docked it
leaves in the same step. The emptied carrier returns to the
cytosol. The liganded, p300-bound element templates at twice the
unliganded weight until it resets, which returns p300 and the acid.

What limits. FABP4 by default, then p300, which l07_auts2 keeps
near 1 U. Each loaded carrier withholds one oleate from ACSL1
activation and the other oleate users. Each coactivated element
withholds one p300 from the TFF1 cycle, the AUTS2 sites and the
CITED2 pair, and returns its NCOR1 to PPARalpha masking, SETD5 and
the LXR holds. More glycerol kinase then captures more of the
glycerol that the same lipolysis releases.

l07_pparg_corepressor reads cytosolic oleate directly for NCOR1
exchange on the pair in solution. Here the acid reaches the
element only on FABP4, so the two readings of agonist differ and
both are replaceable. Oleate stands in for fatty acid-like ligands
in general. NCOA1, NCOA2, PGC-1alpha and the Mediator members
listed are not assigned at this element and are unknown, not zero.
The p300 acetyltransferase is given no substrate here.

Assumed. Carrier rates are those l08_fabp7 uses for its tighter
ligand class, not FABP4 measurements. The handoff is one concerted
step at 1/(U² T), the coactivated residence is 2 T and the
twofold weight is illustrative. Total hepatocyte FABP4 (PMID
35579278, EV2 Tab3 row 3564, 3.97e4 copies per cell) is not an
adipocyte value and is not used.

Conditional on FABP4, a PPARgamma2 pulse and free oleate. Compare
glycerol kinase message and NCOR1 left on the element with and
without FABP4 at matched oleate. Count one oleate per loaded
carrier and per coactivated element, and one p300 and one pair per
coactivated element. Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter,
    reads_amount, spend,
)
from runs import accessibility as ac
from runs.contributions import l07_pparg_gk_ncor1 as gene, transcription as tx
from runs.contributions.l01_lipe import oleate
from runs.contributions.l07_auts2 import p300
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import ncor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class LipidChaperone(Component):
    source = (
        "PMID 12077340 for ligand-dependent nuclear relocation. One acid "
        "per carrier. Borrow l08_fabp7 values: 1/(U T) loading, 0.25/T "
        "unloading, 0.5/T nuclear entry of the loaded form and 0.25/T return."
    )
    apo: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    back = parameter(0.25 / T, nonnegative=True)
    take = cycle(rate=association * apo * cargo,
                 per_cycle=[move(1, apo, loaded), spend(1, cargo)], publish_extent=True)
    give = cycle(rate=off * loaded, per_cycle=[move(1, loaded, apo), form(1, cargo)])
    enter_nucleus = flow(source=loaded, target=nuclear, rate=entry * loaded, publish_total=True)
    leave_nucleus = flow(source=nuclear, target=loaded, rate=back * nuclear)


class LigandedExchange(Component):
    source = (
        "PMID 12077340, 10075656, 15681609. One acid and one p300 per "
        "element. Assume a concerted 1/(U² T) handoff from the nuclear "
        "carrier, equal on docked and undocked elements, with rapid "
        "return of the emptied carrier, and a 2 T coactivated residence. "
        "Reset returns the acid to the free cytosolic pool."
    )
    carrier: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    coactivated: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    handoff = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=handoff * carrier * coactivator * occupied,
                   per_cycle=[spend(1, carrier), form(1, apo), spend(1, coactivator),
                              move(1, occupied, coactivated)], publish_extent=True)
    displace = cycle(rate=handoff * carrier * coactivator * docked,
                     per_cycle=[spend(1, carrier), form(1, apo), spend(1, coactivator),
                                move(1, docked, coactivated), form(1, corepressor)],
                     publish_extent=True)
    reset = cycle(rate=release * coactivated,
                  per_cycle=[move(1, coactivated, occupied), form(1, coactivator), form(1, ligand)])


class CoactivatedOutput(Component):
    source = (
        "PMID 15681609, direction only. The l04_mnt completion share at "
        "an assumed twofold weight per liganded, p300-bound element."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    weight = parameter(2, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * weight * available / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


apo, loaded = cytosolic = tuple(cell.stock(cytosol, key, U) for key in ("apo_fabp4", "fabp4_oleate"))
nuclear = cell.stock(nucleus, "nuclear_fabp4_oleate", U)
coactivated = cell.stock(nucleus, "gk_pparg2_rxra_oleate_ep300", U)
# Oleate, p300 and NCOR1 each have one policy with their owners. The
# occupied and docked elements have theirs in l07_pparg_gk_ncor1. Apo
# FABP4 is drawn by loading and by its loss, and the nuclear carrier by
# return and by handoff, so both get a policy here. The cytosolic loaded
# carrier and the coactivated element are each drawn by one component.
parts: tuple[Component, ...] = (
    # The carrier's source is the translation in l07_fabp4_pparg, so no
    # effective supply sits here. The loss keeps its one owner here.
    degradation(apo, 0.1 / T, source="Assume a 10 T apo lifetime, as for FABP7. Loaded carrier is protected."),
    Access(pool=apo).named("l07b_fabp4_apo_access"),
    LipidChaperone(apo=apo, cargo=oleate, loaded=loaded, nuclear=nuclear).named("l07b_fabp4_carrier"),
    Access(pool=nuclear).named("l07b_fabp4_nuclear_access"),
    LigandedExchange(carrier=nuclear, apo=apo, coactivator=p300, corepressor=ncor,
                     occupied=gene.occupied, docked=gene.held, coactivated=coactivated,
                     ligand=oleate).named("l07b_gk_pparg_liganded_exchange"),
    CoactivatedOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=coactivated,
                      message=gene.message).named("l07b_gk_pparg_coactivated_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*cytosolic, nuclear, coactivated)}
