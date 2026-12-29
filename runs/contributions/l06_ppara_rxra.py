"""R-HSA-400204, PPARA binds RXRA. l04_pparg_rxra pairs PPARG2 with
RXRA this way and notes that other RXR partners are not resolved; this
adds the PPARalpha one, with the same pool on both sides.

The free partner that becomes limiting is RXRalpha, the shared
heterodimer partner of l10_fxr_p160. The competing reactions that see
it: the PPARG2 pairing of l04_pparg_rxra, the FXR and SHP complexes of
l10_fxr and l10_fxr_p160, and the RAR routes that read an RXR-containing
receptor. Responsive PPARalpha is depleted in the same step, so what
sees that is the element binding of its own target modules
(l04_acadm_ppara, l04_apoa1_ppara, l04_abca1_ppara, l04_me1_ppara and
the CPT1A route) and the SUMO1 masking of l10_ppara.

An inconsistency this exposes, and does not fix: those target modules
bind responsive PPARalpha to their elements directly, without debiting
RXRalpha, so the pair formed here is not what they use. Until one of
them is rewired to take the pair, this module represents the
sequestration of both receptors in a soluble heterodimer, not their
activation at a response element. Making the elements take the pair is
the next change, in those modules rather than here.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_pparg_rxra import ReceptorPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fxr_p160 import rxra
from runs.contributions.l10_ppara import receptor
from runs.nuclear_inventory import cell, nucleus


class AlphaPairing(ReceptorPairing):
    source = (
        "R-HSA-400204 with PMID 10529898, 18288277, 11330046 and "
        "8386511 as its references, as recalled and not re-read here: "
        "PPARalpha works as a 1:1 heterodimer with RXRalpha on direct "
        "repeat elements. No association rate is reported. Borrowed "
        "unchanged from the PPARG2 pairing in l04_pparg_rxra: 1/(U T) "
        "encounter and 0.5/T separation for a 2 T pair, both "
        "replaceable there and here. Assumed: no preference between "
        "the two PPAR isoforms for RXRalpha at equal amounts, and no "
        "ligand requirement for the pairing itself, as that module "
        "also assumes."
    )


# Owned here: the PPARalpha:RXRalpha pair. Responsive PPARalpha keeps its
# owner (l10_ppara) and free RXRalpha keeps l10_fxr_p160 with the policy
# there.
paired = cell.stock(nucleus, "ppara_rxra", U)
parts: tuple[Component, ...] = (
    AlphaPairing(receptor=receptor, partner=rxra, paired=paired).named("l06_ppara_rxra_pairing"),
    Access(pool=paired).named("l06_ppara_rxra_access"),
)
start: dict[Stock, Quantity] = {paired: 0 * U}
