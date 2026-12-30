"""VNUT cargo choice and conditional GTP cleavage inside secretory vesicles.

ADP and GTP compete with ATP through the existing free SLC17A9 sites
and empty vesicle equivalents. One encounter reserves one site, one
nucleotide and one empty vesicle until dissociation or loading.
Successful transport returns the free site. Assume a positive vesicle
potential and permissive chloride as in l08_vnut. No ATP hydrolysis
is assigned to nucleotide loading.

Assume a compatible ENTPD7-positive vesicle cohort. The annotation
supports GTP hydrolysis but does not establish colocalization or
timing. Allow processing both before and after calcium priming.
Each processed vesicle retains one GDP and one Pi until fusion.
Keep all three phosphates with that vesicle until then. Preserve
bound calcium through hydrolysis of any primed cargo. Water and
luminal acid-base exchange are buffered. ADP joins extracellular
ENTPD2 products. Leave further guanine nucleotide use unresolved.

For the membrane balance sum empty, reserved, ATP-, ADP-, GTP- and
GDP-bearing vesicles in either priming state and delivered membrane.
Each fusion draws one ready SNARE and returns one calcium, including
when the nucleotide has been hydrolysed. No extra sensors or vesicle
supply are added. All new amounts start empty pending input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_vnut import NucleotideRelease, active, delivered, empty
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l11_entpd2 import adp
from runs.contributions.l11_exocyst import ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VesicleReservation(Component):
    source = (
        "Q9BYT1, RHEA:75783 and 75787, PMIDs 18375752 and 23467297. "
        "Assume encounter coefficients in 1/(U T), 1 U chloride "
        "and vesicle scales, 1/T escape and 1/T loading. The ATP "
        "affinity is not an ADP or GTP measurement."
    )
    carrier: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    passage = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=(association * carrier * cargo * vesicle / (1 * U + vesicle)
              * chloride / (1 * U + chloride)),
        per_cycle=[move(1, carrier, occupied), spend(1, vesicle), spend(1, cargo)],
    )
    release = cycle(
        rate=escape * occupied,
        per_cycle=[move(1, occupied, carrier), form(1, vesicle), form(1, cargo)],
    )
    fill = cycle(
        rate=passage * occupied,
        per_cycle=[move(1, occupied, carrier), form(1, loaded)],
        publish_extent=True,
    )


class LuminalGTPase(Component):
    source = (
        "Q9NQZ7, RHEA:23680, GO:0003924 IDA, PMID 11278936. "
        "Select GTP from the ribonucleoside triphosphate class. "
        "Assume a 1 U midpoint in accessible loaded vesicles and "
        "1/T maximum turnover per active site."
    )
    enzyme: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    primed_product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + before + after)
    cleave = cycle(
        rate=_rate * before, per_cycle=[move(1, before, cleaved)],
        publish_extent=True,
    )
    cleave_primed = cycle(
        rate=_rate * after, per_cycle=[move(1, after, primed_product)],
        publish_extent=True,
    )


class PairedProductRelease(Component):
    source = (
        "Borrow the calcium and fusion steps of l08_vnut. "
        "One calcium binds at 1/(U T), dissociates at 1/T and "
        "is released on fusion at 2/(U T) with a ready SNARE. "
        "Release both GDP and Pi at this last transition."
    )
    ca: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * loaded * ca,
                 per_cycle=[move(1, loaded, primed), spend(1, ca)])
    unbind = cycle(rate=off * primed,
                   per_cycle=[move(1, primed, loaded), form(1, ca)])
    fuse = cycle(
        rate=pairing * primed * ready,
        per_cycle=[move(1, primed, membrane), move(1, ready, cis),
                   form(1, gdp), form(1, pi), form(1, ca)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "vesicle_active_entpd7", U)
adp_site = cell.stock(cytosol, "vnut_reserved_adp", U)
gtp_site = cell.stock(cytosol, "vnut_reserved_gtp", U)
adp_loaded = cell.stock(cytosol, "vnut_adp_loaded", U)
gtp_loaded = cell.stock(cytosol, "vnut_gtp_loaded", U)
gdp_loaded = cell.stock(cytosol, "vnut_gdp_pi_loaded", U)
adp_primed = cell.stock(cytosol, "vnut_adp_primed", U)
gtp_primed = cell.stock(cytosol, "vnut_gtp_primed", U)
gdp_primed = cell.stock(cytosol, "vnut_gdp_pi_primed", U)
outside_gtp = cell.stock(cytosol, "gtp_outside", U)
outside_gdp = cell.stock(cytosol, "gdp_outside", U)
parts: tuple[Component, ...] = (
    VesicleReservation(
        carrier=active, vesicle=empty, chloride=chloride_in, cargo=adp_c,
        occupied=adp_site, loaded=adp_loaded, association=0.5 / (U * T),
    ).named("met_vnut_adp"),
    VesicleReservation(
        carrier=active, vesicle=empty, chloride=chloride_in, cargo=gtp,
        occupied=gtp_site, loaded=gtp_loaded, association=0.25 / (U * T),
    ).named("met_vnut_gtp"),
    LuminalGTPase(
        enzyme=enzyme, before=gtp_loaded, cleaved=gdp_loaded,
        after=gtp_primed, primed_product=gdp_primed,
    ).named("met_entpd7_gtp"),
    NucleotideRelease(
        ca=calcium, loaded=adp_loaded, primed=adp_primed, delivered=delivered,
        released=adp, ready=ready, cis=cis,
    ).named("met_vnut_adp_release"),
    NucleotideRelease(
        ca=calcium, loaded=gtp_loaded, primed=gtp_primed, delivered=delivered,
        released=outside_gtp, ready=ready, cis=cis,
    ).named("met_vnut_gtp_release"),
    PairedProductRelease(
        ca=calcium, loaded=gdp_loaded, primed=gdp_primed, membrane=delivered,
        ready=ready, cis=cis, gdp=outside_gdp, pi=phosphate,
    ).named("met_vnut_gdp_release"),
    Access(pool=adp_site, ceiling=4 / T).named("met_vnut_adp_reserved_access"),
    Access(pool=gtp_site, ceiling=4 / T).named("met_vnut_gtp_reserved_access"),
    Access(pool=gtp_loaded, ceiling=3 / T).named("met_vnut_gtp_loaded_access"),
    Access(pool=gdp_primed, ceiling=3 / T).named("met_vnut_gdp_primed_access"),
    synthesis(enzyme, 0 * U / T, source="Optional inserted ENTPD7 sites."),
    degradation(enzyme, 0.02 / T, source="Assume 50 T membrane residence."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (
        enzyme, adp_site, gtp_site, adp_loaded, gtp_loaded, gdp_loaded,
        adp_primed, gtp_primed, gdp_primed, outside_gtp, outside_gdp,
    )
}
