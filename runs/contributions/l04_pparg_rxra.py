"""PPARgamma2 pairs with RXRalpha before adipocyte promoter occupancy.

Reactome R-HSA-381262 (release 99, nucleoplasm): PPARG + RXRA ->
PPARG:RXRA. "ARF6" is adipocyte regulatory factor 6, the aP2 enhancer
activity identified as this heterodimer in adipocyte nuclear extracts
(Tontonoz et al. 1994, Nucleic Acids Res 22:5628, PMID 7838715). It
is not the ARF6 GTPase of l02_arap2, so nothing is connected there.

Measured, direction only. Chandra et al. 2008 (Nature 456:350, PMID
19043829) resolve the intact pair on a DR1 element with one receptor
per half-site. Lu et al. 2008 (PMID 17980149) report that RXRalpha
changes the PPARgamma AF-2 helix in solution. Fadel et al. 2020
(J Biol Chem 295:10045, PMID 32513869) report competition for a
limited RXRalpha pool in live HEK293 nuclei, with RARalpha ahead of
PPARgamma without agonist. Dahal et al. 2023 (eLife 92979) instead
find the partner limiting in U2OS. Which side limits is cell-specific.

Model. Mobile PPARgamma2 (translated in l04_vstm2a, tagged by
SCF-FBXO9 in l09_fbxo9) and free nuclear RXRalpha form one pair.
Only the pair occupies the adipocyte ELOVL3 promoter cohort of
l10_pparg, replacing the earlier monomer rebinding. Each active or
SUMO1-marked promoter equivalent therefore holds one RXRalpha.

What limits. With unit RXRalpha and a promoter-scale receptor pulse,
PPARgamma2 is limiting and most of it is paired. Lower RXRalpha
supply towards that scale and RXRalpha limits instead: unpaired
receptor accumulates, FBXO9 recognition takes a larger share and
ELOVL3 promoter reentry falls. Sum free + paired + active + marked
for RXRalpha, apart from its own supply and loss.

Assumed. Rates are in U and T without a conversion to copies or
seconds. FBXO9 access to paired receptor is unknown and set aside,
an upper bound on protection by the partner. Ligand, corepressor
exchange (R-HSA-381290, R-HSA-381309) and other RXR partners are
not resolved. The preassembled RAR/RXR pulse in l04_rxra does not
draw on this pool yet. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_fbxo9 import mobile, vacant
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pparg import active
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ReceptorPairing(Component):
    source = (
        "Reactome R-HSA-381262. PMID 7838715 and PMID 19043829 support "
        "a 1:1 PPARgamma:RXRalpha pair. Borrow the 1/(U T) encounter "
        "scale used for promoter reentry in l09_fbxo9. Assume 0.5/T "
        "separation, a 2 T pair lifetime matching promoter residence. "
        "No in-cell exchange rate was found. Both are replaceable."
    )
    receptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=association * receptor * partner,
                 per_cycle=[spend(1, receptor), spend(1, partner), form(1, paired)],
                 publish_extent=True)
    part = cycle(rate=separation * paired,
                 per_cycle=[spend(1, paired), form(1, receptor), form(1, partner)],
                 publish_extent=True)


class PairedOccupancy(InhibitorBinding):
    source = (
        "PMID 19043829: the pair, not a lone receptor, fills a DR1 "
        "element. One pair per effective ELOVL3 promoter. Keep the "
        "l09_fbxo9 values, 0.5/T escape and 1/(U T) reentry, so only "
        "the bound species changes. Departure returns the intact pair."
    )


rxra = cell.stock(nucleus, "free_rxra", U)
dimer = cell.stock(nucleus, "pparg2_rxra", U)
parts: tuple[Component, ...] = (
    ReceptorPairing(receptor=mobile, partner=rxra, paired=dimer).named("l04_pparg2_rxra_pairing"),
    PairedOccupancy(inhibitor=dimer, partner=vacant, bound=active).named("l04_pparg2_rxra_promoter"),
    # One policy per stock, here for the two pools this file owns. Pairing
    # and loss draw free RXRalpha. Separation and occupancy draw the pair.
    Access(pool=rxra).named("l04_free_rxra_access"),
    Access(pool=dimer).named("l04_pparg2_rxra_access"),
    synthesis(rxra, 0.1 * U / T, source=(
        "Assumed supply of nuclear RXRalpha, lumping translation, folding "
        "and import. Holds 1 U against the loss below. Not a measurement."
    )),
    degradation(rxra, 0.1 / T, source=(
        "Assume a 10 T lifetime for unpaired RXRalpha, as for other free "
        "nuclear factors here. Paired and promoter-bound RXRalpha are "
        "exempt, a simplification. No human half-life was in the tables."
    )),
)
start: dict[Stock, Quantity] = {rxra: 1 * U, dimer: 0 * U}
