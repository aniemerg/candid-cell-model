"""Q96HB5, PMID 28422092, human interphase subdistal appendages.
ODF2 anchors CCDC120 and separate domains recruit CEP170 and ninein.
Represent ODF2 as an abundant localization cue at low adaptor input,
including MARK4-bound sites without asserting exclusion. Assume rapid
coincident recruitment of the two clients and stable assembly over
the pulse. Follow only the cohort with both contacts. Supply optional
appendage-local CCDC68 as a competitor for the same CEP170.

Compare polymer exposed to shortening at fixed CCDC120 with and
without competing CCDC68. Protect one end-equivalent dimer per anchor
without sequestering whole tracks. Count loaded and anchored in all
three subunit balances, alternative also in CEP170 and anchored in
polymer. No stoichiometry or strength of mechanical anchoring inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l12_cp110 import odf2, occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SubdistalAssembly(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    cep: Stock = reads_amount(U)
    nin: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    # Borrow ODF2 half response 1 U, 1 T encounters at unit
    # partners and saturating ODF2, 4 T residence from MARK4.
    limit = parameter(2 / T, nonnegative=True)
    access = share(cep, capacity=limit * cep, grant=proportional)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    _cue = (free + marked) / (1 * U + free + marked)
    build = cycle(rate=recruit * adaptor * cep * nin * _cue,
                  per_cycle=[move(1, adaptor, loaded), spend(1, cep), spend(1, nin)])
    diverge = cycle(rate=bind * cep * competitor,
                    per_cycle=[move(1, cep, alternative), spend(1, competitor)])
    anchor = cycle(rate=bind * loaded * polymer,
                   per_cycle=[move(1, loaded, anchored), spend(1, polymer)], publish_extent=True)
    release = cycle(rate=off * anchored,
                    per_cycle=[move(1, anchored, loaded), form(1, polymer)])


adaptor, cep, nin, competitor, alternative, loaded, anchored = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_ccdc120", "free_cep170", "free_ninein", "appendage_ccdc68",
        "ccdc68_cep170", "ccdc120_cep170_nin", "ccdc120_cep170_nin_end",
    )
)
parts: tuple[Component, ...] = (
    SubdistalAssembly(free=odf2, marked=occupied, adaptor=adaptor, cep=cep, nin=nin,
                      competitor=competitor, alternative=alternative, loaded=loaded,
                      polymer=polymer, anchored=anchored),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
