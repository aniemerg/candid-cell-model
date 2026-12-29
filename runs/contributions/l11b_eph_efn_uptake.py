"""Clathrin uptake of the engaged EPH:EFN complex, limited by pit supply
and set by Rac1-GTP, returning AP-2 and coat to the shared endocytic pools.

R-HSA-3928654, in R-HSA-3928665 EPH-ephrin mediated repulsion of cells
(Reactome human release 99), is a BlackBoxEvent for clathrin-mediated
internalisation of EPH:EFN complexes. Its listed roles are the AP-2
heterotetramer subunits AP2A1 O95782, AP2A2 O94973, AP2B1 P63010,
AP2M1 Q96CW1 and AP2S1 P53680 (input and output) with DNM1 Q05193 as
output. Reference PMID 15351694 (Parker et al., Biochem Biophys Res
Commun 2004;323:17-23, HUVEC and 293 cells): soluble EphB1-Fc clusters
ephrin-B1-GFP at the surface and drives its internalisation to endosomes,
and a dominant-negative dynamin mutant or potassium depletion blocks it.
That is the experiment behind "clathrin- and dynamin-dependent" here; it
is the ligand-side (reverse) direction, while the cohort this cell
already carries is receptor-side, so the requirement is transferred.

Which incoming partner limits the step. Three, in the model and in the
experiments: (1) a finished AP-2/EPN3 coated pit, the shared
`ap2_epn3_coated_pit` of l09_epsin_egfr, which potassium depletion
removes in PMID 15351694; (2) active dynamin, the `active_dnm1_teams`
of l11_dnm1, which the dominant-negative mutant removes, retained here
as catalyst with one effective GTP per vesicle; (3) Rac1-GTP. PMID
12973357 (Marston, Dickinson and Nobes, Nat Cell Biol 2003;5:879-88;
EphB4/ephrinB2 in Swiss 3T3 fibroblasts, with the same events in primary
human endothelial cells) shows internalisation of the full-length
receptor-ligand complex depends on actin polymerisation, which depends
on Rac signalling in the receptor-expressing cell. Rac1-GTP is therefore
read as a regulator, not consumed, from the shared `rac1_gtp` pool that
l11_armus owns and KALRN (l12_kalrn) loads, and the same pool that
l11_armus reads as an Armus competitor. A Rac-independent basal route is
kept, since PMID 15351694 sees uptake without any Rac manipulation.

What another component sees. The substrate is the engaged, kinase
competent EphA4:ephrin-A cohort `ephrin_engaged_epha4` declared in
l08_ngef, so uptake now competes with ephexin-1 docking for the same
receptor under that stock's allocation ceiling: more uptake leaves less
docked and marked NGEF, hence less RhoA-GTP in `membrane_rhoa_gtp` and
less DIAPH1-driven ACTB polymerisation in l02_arhgap18. This is the
termination of adhesion that PMID 12973358 (Zimmer, Palmer, Köhler and
Klein, Nat Cell Biol 2003;5:869-78) reports: endocytosis of contact
induced EphB-ephrinB complexes removes them from the surface and is
sufficient to promote detachment. Compare RhoA-GTP and ACTB filament
with and without a competent pit at matched engaged receptor.

What the product is next used for. One AP-2 tetramer equivalent returns
to `available_ap2` (l11_gapvd1), where ApTwoSeed draws it for the next
pit and EpsinSelection and MuSelection draw it for EGFR and transferrin
receptor selection, so this cargo adds to the adaptor turn-over those
routes share. The stripped pit returns as one unit of
`dnm1_released_epn3_coat` (l11_dnm1), which DNAJC6 and HSPA8 uncoat to
give back EPN3 membrane and AP1B clathrin lattice. Both are the "output"
roles the Reactome event lists for AP-2 and DNM1.

Quantities. Measured: none of the rates. The packet's primary human
hepatocyte totals (PMID 35579278 EV2 Tab3) give AP2A2 1.94e+05 and
AP2B1 4.69e+05 copies/cell, a 2.4-fold spread across subunits of a
1:1:1:1 heterotetramer, so they cannot fix an assembled adaptor amount
and none is set from them; AP-2 is carried as tetramer equivalents in
the pool l11_gapvd1 owns. The non-dividing hepatocyte half-lives (PMID
29449567 Data 2 rows 250-253: AP2A1 58.267/53.136 h, AP2A2 90.189/92.44
h, AP2B1 87.551/82.84 h, AP2M1 81.814/77.273 h) are gene-level, whole
cell and in hours, with no hours-to-T mapping, and adaptor loss already
has an owner, so no loss is added here. Borrowed: capture and release
from the EGFR and DNER steps in this cell. Assumed: the basal and
Rac1-saturated scission scale and the clearance of the internalised
complex. Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ngef import receptor
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EphEfnUptake(Component):
    source = (
        "R-HSA-3928654 with PMID 15351694 (clathrin- and "
        "dynamin-dependent internalisation of the engaged EPH:EFN "
        "complex) and PMID 12973357 (Rac-dependent internalisation of "
        "the full-length receptor-ligand complex). Borrow the 1/(U T) "
        "capture and 0.5/T release of the EGFR and DNER selection "
        "steps in this cell, taking one complex per AP-2 in a finished "
        "EPN3 pit. Borrow the l11_dnm1 unit-input scission form with "
        "one effective GTP per vesicle and water buffered. Split that "
        "scission scale into an assumed Rac-independent quarter, which "
        "PMID 15351694 sees with no Rac manipulation, and three "
        "quarters that need Rac1-GTP; the fourfold span and the 0.1 U "
        "half-response are assumed, not measured, and the dependence "
        "is saturable so the rate never divides by an empty pool. "
        "Active dynamin and Rac1-GTP are read and retained; the pit, "
        "the complex and one GTP are spent. Limiting case: only the "
        "undocked engaged cohort is taken up, so any uptake of "
        "receptor still carrying ephexin-1 is absorbed into the "
        "docking route, and clustering, ectodomain cleavage and the "
        "reverse (ligand-side) direction are left out."
    )
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.25 / (U * U * T), nonnegative=True)
    boosted = parameter(0.75 / (U * U * T), nonnegative=True)
    half = parameter(0.1 * U, nonnegative=True)
    capture = cycle(rate=association * receptor * site,
                    per_cycle=[move(1, receptor, bound), spend(1, site)])
    escape = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, receptor), form(1, site)])
    deliver = cycle(
        rate=(basal + boosted * regulator / (half + regulator)) * dynamin * bound * donor,
        per_cycle=[move(1, bound, early), form(1, adaptor), form(1, coat),
                   move(1, donor, spent), form(1, pi)], publish_extent=True)


# Both states hold one engaged EphA4:ephrin-A complex. Selected also holds the
# pit's AP-2, PIP2, clathrin and EPN3; internal holds none of them, since the
# deliver cycle hands the adaptor and the stripped coat straight back.
selected = cell.stock(cytosol, "ap2_epn3_ephrin_engaged_epha4", U)
internal = cell.stock(cytosol, "early_endosomal_eph_efn", U)
parts: tuple[Component, ...] = (
    # Escape and delivery both draw on the selected cohort.
    Access(pool=selected).named("l11b_eph_efn_pit_access"),
    EphEfnUptake(receptor=receptor, site=competent, bound=selected, early=internal,
                 adaptor=free, coat=detached, dynamin=active, regulator=rac,
                 donor=gtp, spent=gdp, pi=phosphate_c).named("l11b_eph_efn_uptake"),
    degradation(internal, 0.1 / T, source=(
        "Assumed first-order clearance of the internalised complex at "
        "0.1/T, a 10 T mean residence borrowed from the endolysosomal "
        "lifetimes used elsewhere in this cell. PMID 12973358 shows "
        "removal from the surface and detachment but does not resolve "
        "the later fate, so endosomal re-signalling and return to the "
        "surface are unknown here rather than zero; this loss keeps "
        "the pool from accumulating without claiming a degradation "
        "route. It owns the only loss of this stock.")),
)
# Empty by default: the route is silent until l08_ngef's conditional neuronal
# engaged-receptor input and a finished AP-2/EPN3 pit are both present.
start: dict[Stock, Quantity] = {selected: 0 * U, internal: 0 * U}
