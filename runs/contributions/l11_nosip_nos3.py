"""Cytoplasmic NOSIP moves coupled NOS3 dimers from caveolae to the cytoskeleton.

With a nuclear NOSIP pulse and KLF2-driven NOS3, raise shuttle.export
toward a G2-like distribution and compare NO, CYGB flux, NOSTRIN
caveolar entry and nuclear PP2A marking. The caveolar complex still
makes NO. The internal complex does not, and its release returns the
dimer to the membrane pool and NOSIP to the cytoplasm. Count NOSIP
across nuclear, cytoplasmic and both bound stocks. Each complex keeps
one coupled dimer with its two BH4. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l11_nos1 as nos
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_klf2 import EndothelialSynthase, active as dimer
from runs.contributions.l09_nosip import ligase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NosipShuttle(Component):
    source = (
        "Q9Y314. PMID 16135813 endothelial NOSIP is mainly nuclear and "
        "accumulates in the cytoplasm in G2, where it lowers eNOS "
        "activity. PMC9974451 transportin 1 as an import receptor. "
        "No cell-cycle stock is read, so export is the G2 handle. "
        "Assume 0.05/T export against 0.5/T return for the mostly "
        "nuclear interphase state, about one in eleven outside. Raise "
        "export to compare. Carrier, Ran and energy use lumped. Supply "
        "and loss act on the nuclear pool in l09_nosip. PMID 35579278 "
        "EV2 Table 3 row 10281 estimates 64100 copies per hepatocyte, "
        "whole cell, with compartment split and copies/U unresolved."
    )
    nuclear: Stock = reads_amount(U)
    cytoplasmic: Stock = reads_amount(U)
    export = parameter(0.05 / T, nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    leave = flow(source=nuclear, target=cytoplasmic, rate=export * nuclear, publish_total=True)
    back = flow(source=cytoplasmic, target=nuclear, rate=retrieval * cytoplasmic)


class NosipHold(SkaPairing):
    source = (
        "R-HSA-203553 P29474 with Q9Y314. PMID 11149895 NOSIP binds "
        "the eNOS oxygenase domain at caveolae, a caveolin-1 scaffolding "
        "peptide blocks the complex. Assume one NOSIP per coupled dimer. "
        "Borrow the NOSTRIN route 1/(U T) encounter and 0.5/T escape. "
        "Bound dimers neither dissociate nor enter the CAV1 route."
    )


class CaveolarComplexSynthase(EndothelialSynthase):
    source = (
        "PMID 11149895 attributes the lower NO release to movement away "
        "from caveolae, not to a measured catalytic block. Assume the "
        "caveolar complex keeps the full l07_klf2 eNOS law and the same "
        "cosubstrate accounting until it is withdrawn."
    )


class NosipTranslocation(Component):
    source = (
        "R-HSA-203680. PMID 11149895 NOSIP shifts eNOS from the plasma "
        "membrane to intracellular sites, PMID 16135813 to the actin "
        "cytoskeleton in G2. Borrow the NOSTRIN caveolar entry 1/T with "
        "its 1 U filament midpoint, filament read and not consumed. "
        "Internal enzyme is inactive. Assume a 5 T internal residence, "
        "then rapid retargeting of the dimer to the membrane pool and "
        "return of NOSIP to the cytoplasmic pool. Carrier membrane, "
        "motors and palmitate cycling not resolved."
    )
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    reset = parameter(0.2 / T, nonnegative=True)
    withdraw = cycle(rate=transit * surface * actin / (actin + 1 * U),
                     per_cycle=[move(1, surface, internal)], publish_extent=True)
    recycle = cycle(rate=reset * internal,
                    per_cycle=[move(1, internal, enzyme), form(1, carrier)], publish_extent=True)


free = cell.stock(cytosol, "cytoplasmic_nosip", U)
# Caveolar complex. The name predates the split from the internal complex.
held = cell.stock(cytosol, "nos3_coupled_dimer_nosip", U)
internal = cell.stock(cytosol, "cytoskeletal_nos3_dimer_nosip", U)
shuttle = NosipShuttle(nuclear=ligase, cytoplasmic=free).named("l11b_nosip_shuttle")
parts: tuple[Component, ...] = (
    shuttle,
    NosipHold(first=dimer, second=free, pair=held).named("l11b_nos3_nosip_hold"),
    CaveolarComplexSynthase(enzyme=held, ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline,
                            reduced=nos.nadph, oxidized=nos.nadp, o2=nos.oxygen,
                            product=nos.nitric_oxide).named("l11b_caveolar_nos3_nosip_synthase"),
    NosipTranslocation(surface=held, internal=internal, actin=filament, enzyme=dimer,
                       carrier=free).named("l11b_nos3_nosip_translocation"),
    Access(pool=free).named("l11b_cytoplasmic_nosip_access"),
    Access(pool=held).named("l11b_caveolar_nos3_nosip_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U, internal: 0 * U}
