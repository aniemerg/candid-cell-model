"""Post-signal partition between cytosolic SMAD1 trimers and CBP recruitment.

CPX-144 Q15797(3) and Description suggest poor nuclear entry without
SMAD4. Treat homotrimer entry as negligible on this interval. UniProt
Q15797 (PMIDs 21454478, 33667543) supports a 2:1 SMAD1/4 alternative.
Letting both routes compete in the same pool is an explicit assumption.
PMID 10673036, p300/CBP binding and transcription assays, motivates
coactivator recruitment. Reserve one CBP equivalent for an untracked
target while bound, reducing free CREBBP for the existing H3 writer.

Start with no pulse. Compare 1 U phosphorylated SMAD1 with and without
0.5 U SMAD4. No new phosphorylation, synthesis or degradation in this
closed pulse. Track trimers as complexes, so each homotrimer counts three
SMAD1 equivalents and each mixed state two. Use equal encounter scales
at 1 U and a 2 T residence time borrowed from reader release. All routes
lump multistep events, including import with heterotrimer assembly and
export with dissociation. No absolute affinity or transport rate inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.acetylation import crebbp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmadChoice(Component):
    source = "CPX-144 and Q15797. Use proportional demand with 2/T turnover ceilings."
    activated: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    pulse_access = share(activated, capacity=ceiling * activated, grant=proportional)
    mixed_access = share(mixed, capacity=ceiling * mixed, grant=proportional)
    self_binding = parameter(1 / (U * U * T), nonnegative=True)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    trimerize = cycle(
        rate=self_binding * activated * activated * activated,
        per_cycle=[spend(3, activated), form(1, homo)],
    )
    dissociate = cycle(rate=release * homo, per_cycle=[spend(1, homo), form(3, activated)])
    enter = cycle(
        rate=pairing * activated * activated * partner,
        per_cycle=[spend(2, activated), spend(1, partner), form(1, mixed)],
    )
    leave = cycle(
        rate=release * mixed,
        per_cycle=[spend(1, mixed), form(2, activated), form(1, partner)],
    )
    recruit = cycle(
        rate=capture * mixed * cbp,
        per_cycle=[spend(1, mixed), spend(1, cbp), form(1, recruited)],
    )
    detach = cycle(
        rate=release * recruited,
        per_cycle=[spend(1, recruited), form(1, mixed), form(1, cbp)],
    )


smad1_p = cell.stock(cytosol, "phospho_smad1", U)
smad4 = cell.stock(cytosol, "smad4", U)
homotrimer = cell.stock(cytosol, "smad1_homotrimer", U)
heterotrimer = cell.stock(nucleus, "smad1_smad4", U)
bound = cell.stock(nucleus, "smad1_smad4_cbp", U)
start: dict[Stock, Quantity] = {
    smad1_p: 0 * U, smad4: 0.5 * U, homotrimer: 0 * U, heterotrimer: 0 * U, bound: 0 * U,
}
choice = SmadChoice(
    activated=smad1_p, partner=smad4, homo=homotrimer, mixed=heterotrimer,
    cbp=crebbp, recruited=bound,
)
parts: tuple[Component, ...] = (choice,)
