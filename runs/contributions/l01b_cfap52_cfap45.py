"""Q8N1V2 with PMID 33139725. Co-incorporate CFAP52 with CFAP45 into one
doublet lumen position, so the pair both exposes the CFAP52 site that AK8
uses and holds the axoneme track against erosion.

The supplied record places CFAP52 and CFAP45 in one assembly with AK8.
l01_cfap52 already docks AK8 on accessible CFAP52 and l01_cfap45 on
accessible CFAP45, but accessible_cfap52 has no producer, so that route
cannot start, and the association between the two partners is only noted
there ("CFAP52 sites lacking local CFAP45") rather than modelled. Whether
the contact is direct or shared membership of one 48 nm repeat is not
resolved by the record, so this models co-incorporation into one lumen
position and asserts no binary cytoplasmic complex.

What another route sees: doi:10.1038/s41467-019-09051-x (Owa et al.
2019, Nature Communications, Chlamydomonas cryo-ET and mutants) places
FAP45 and FAP52 inside the doublet near the inner junction and reports
that losing FAP45, FAP52 and FAP20 lets the B-tubule detach from the
A-tubule and shortens flagella. PMID 33139725 reports human CFAP45
deficiency as ciliary dysmotility with situs abnormalities. Read
together, the incorporated pair is a stability factor, so it damps the
l12_saxo1 track erosion that otherwise fills axoneme_retired and draws
IFT-delivered tubulin into l06_ift74 repair. The same event supplies the
CFAP52 site, so the adenylate buffering in l12_ak8 responds as well.
Conditional on the motile cilium cohort: like the other unincorporated
CFAP pools this one is an operator-set pulse and is zero in the
reference cell. Implemented here, not run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount,
    reads_flow, spend,
)
from runs.contributions.l01_cfap52 import site
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_cfap276 import scaffold
from runs.contributions.l12_saxo1 import exposed, stability
from runs.nuclear_inventory import cell


class LumenPair(Component):
    source = (
        "Borrowed: the 1 T association at unit partners and the "
        "three-input 1/(U^2 T) form that l12_cfap276 already uses for "
        "coassembly at a supplied repeat position, itself matched to AK8 "
        "capture. Assumed: the exposed track is read, not consumed, as the "
        "lattice offering lumen positions, so beat demand and the track "
        "total in l12_saxo1 are unchanged; one accessible CFAP52 site per "
        "incorporated pair; no release of an incorporated pair over the "
        "pulse, since inner proteins are built in with the doublet rather "
        "than exchanged; and a half effect on erosion at 1 U incorporated "
        "pairs. The suppression is graded, not complete: "
        "doi:10.1038/s41467-019-09051-x reports B-tubule detachment only "
        "when FAP20 is also missing, so the pair is one of several "
        "contributions to doublet stability and the remaining erosion "
        "stands for the rest. The l12_saxo1 loss parameter is 0/T by "
        "default, so this term is visible only in the no-repair "
        "comparison that module defines. Unknown, not zero: no measured "
        "incorporation rate, occupancy per repeat, or stability constant "
        "for the human proteins; no copy number for either partner in the "
        "hepatocyte abundance table, and hepatocytes carry no motile "
        "cilium in any case."
    )
    lattice: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    exposed_site: Stock = reads_amount(U)
    erosion: Flow = reads_flow(U / T)
    association = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    incorporate = cycle(
        rate=association * inner * partner * lattice,
        per_cycle=[spend(1, inner), spend(1, partner), form(1, pair), form(1, exposed_site)],
        publish_extent=True,
    )
    shield = control(target=erosion, replace=erosion.baseline * half / (half + pair))


# One CFAP52 and one CFAP45 per incorporated position. The unincorporated
# ciliary cohorts have no turnover owner here, matching l12_cfap276; a
# supply and loss for the mobile forms is a stated gap, not a zero.
inner = cell.stock(cilium, "unincorporated_cfap52", U)
pair = cell.stock(cilium, "doublet_cfap52_cfap45", U)
parts: tuple[Component, ...] = (
    LumenPair(lattice=exposed, inner=inner, partner=scaffold, pair=pair,
              exposed_site=site, erosion=stability.erode).named("l01b_cfap52_lumen_pair"),
)
# Compare axoneme_retired, the l06_ift74 repair draw and AK8 occupancy at
# matched CFAP45 with CFAP52 supplied or withheld. CFAP45 is now shared
# between this A-tubule pairing and the l12_cfap276 B-tubule junction, so
# the two routes compete for one unincorporated cohort.
start: dict[Stock, Quantity] = {inner: 0 * U, pair: 0 * U}
