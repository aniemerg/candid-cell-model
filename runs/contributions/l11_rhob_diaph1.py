"""Endosomal RHOB-GTP recruits DIAPH1 dimers away from cortical RhoA.

With an endosomal RHOB-GTP pulse compare free DIAPH1 dimers, RhoA
driven growth, the MEMO1 and EVL routes and filament subunits. Each
complex holds one RHOB-GTP and one dimer and adds actin from the shared
monomer pool while it lasts. Count RHOB across GTP, GDP and bound
stocks with one bound nucleotide each. Without the pulse nothing
changes. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arhgap18 import dimers
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalFormin(SkaPairing):
    source = (
        "R-HSA-5666070 P62745 with O60610. PMID 15944396 active RhoB "
        "recruits Dia1 to endosomes, PMID 17198702 RhoB with mDia2, the "
        "DIAPH3 alternative, not modeled for lack of a stock. Assume "
        "one RHOB-GTP per preformed DIAPH1 dimer, 1/(U T) encounter "
        "and 2 T residence. The dimer is drawn from the pool that "
        "l02_arhgap18 lets RhoA-GTP activate, so recruitment here "
        "lowers cortical growth. Bound RHOB neither hydrolyses nor "
        "retires."
    )


class EndosomalActin(Component):
    source = (
        "PMID 15944396 RhoB promotes actin assembly on endosomal "
        "membranes through Dia1 and slows endosome transport. Borrow "
        "the l02_arhgap18 maximal 0.5/(U T) growth per dimer, fully "
        "active while RHOB-bound, profilin and ATP implicit. Subunits "
        "join the shared filament stock, not a separate endosomal "
        "coat, and no effect on cargo transport is assigned yet. "
        "Intrinsic GTP hydrolysis borrows the RhoA basal 0.1/T with "
        "the phosphate released and GDP kept. No GEF or GAP is "
        "resolved for RHOB in this pulse."
    )
    complex_: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    grow = flow(source=monomer, target=polymer, rate=elongation * complex_ * monomer,
                publish_total=True)
    reset = cycle(rate=basal * active, per_cycle=[move(1, active, resting), form(1, pi)],
                  publish_extent=True)


active, resting, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "endosomal_rhob_gtp", "endosomal_rhob_gdp", "endosomal_rhob_gtp_diaph1"))
parts: tuple[Component, ...] = (
    EndosomalFormin(first=active, second=dimers, pair=held).named("l11b_rhob_diaph1_recruitment"),
    EndosomalActin(complex_=held, monomer=actb_protein, polymer=filament, active=active,
                   resting=resting, pi=phosphate_c).named("l11b_rhob_endosomal_actin"),
    Access(pool=active).named("l11b_endosomal_rhob_gtp_access"),
    synthesis(active, 0 * U / T, source=(
        "Optional pulse of GTP-loaded endosomal RHOB. Its bound GTP is not drawn from the pool."
    )),
    degradation(active, 0.2 / T, source=(
        "Assume a 5 T lifetime, shorter than other GTPases here since RHOB turns over within hours."
    )),
    degradation(resting, 0.2 / T, source="Same assumed 5 T lifetime for the GDP form."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
