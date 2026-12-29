"""GMNC-driven MCIDAS production and E2F4 competition in an airway pulse.

R-HSA-9960750. Select a preformed GMNC dimer and one existing
E2F4-DP1 pair. PMC4772991, mouse airway expression and human-cell
promoter assays, motivates upstream MCIDAS activation. Assume E2F4
supports that direction as in the E2F5 reporter context. No added
E2F5 or independent DP1 supply.

While producing MCIDAS, both assembled GMNC and its occupied promoter
withhold one pair from MCIDAS-driven DEUP1 induction. Count these with
free E2F4-DP1, multicilin-bound and DEUP1-bound states. Compare at
fixed pair supply and varying dimer input. Assume stable factors as
in l12_mcidas and rapid nuclear import at translation completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l12_mcidas as m, transcription as tx, translation as tr
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GmncBinding(BAF45Binding):
    source = "R-HSA-9960750. Match MCIDAS 1/(U T) capture and 0.5/T release of E2F4-DP1."


class McidasDock(m.DeupBinding):
    source = "PMC4772991. Assume DEUP1-like accessible promoter recruitment."


class McidasOutput(m.DeupOutput):
    source = "Borrow DEUP1 0.001 U background Pol II weight and rapid export."


class MulticilinPairing(Component):
    source = (
        "R-HSA-9960751. Interpret one existing MCIDAS factor unit as "
        "a dimer. Assume a stable dimer with 1/(U T) association, "
        "absorbing identical-reactant multiplicity as in TFAP2A."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=k * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])


class GemininInhibition(BAF45Binding):
    source = (
        "R-HSA-9960751, PMID 24934224. Exact inhibitory stoichiometry "
        "unknown. Assume one effective GMNN unit masks one assembled "
        "MCIDAS dimer-E2F4-DP1 at the assembly exchange rates. The held "
        "state cannot activate DEUP1 or TP73 before release."
    )


chain = cell.stock(nucleus, "mcidas_chain", U)
gmnn = cell.stock(nucleus, "available_gmnn", U)
masked = cell.stock(nucleus, "gmnn_mcidas_e2f4_dp1", U)
dimer = cell.stock(nucleus, "gmnc_dimer", U)
assembled = cell.stock(nucleus, "gmnc_dimer_e2f4_dp1", U)
site = cell.stock(nucleus, "mcidas_promoter", U)
bound = cell.stock(nucleus, "mcidas_promoter_gmnc", U)
message = cell.stock(cytosol, "mcidas_mrna", U)
inactive = cell.stock(cytosol, "inactive_mcidas_mrna", U)
engaged = cell.stock(cytosol, "mcidas_ribosomes", U)
parts: tuple[Component, ...] = (
    MulticilinPairing(chain=chain, pair=m.factor),
    GemininInhibition(scaffold=m.assembled, partner=gmnn, assembled=masked),
    GmncBinding(scaffold=m.pair, partner=dimer, assembled=assembled),
    RemodelerAccess(pool=m.pair).named("e2f4_dp1_access"),
    RemodelerAccess(pool=assembled).named("gmnc_complex_access"),
    McidasDock(free=assembled, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    McidasOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("mcidas_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_mcidas"),
)
start: dict[Stock, Quantity] = {
    chain: 0 * U, gmnn: 0 * U, masked: 0 * U,
    dimer: 0 * U, assembled: 0 * U, site: 0.001 * U, bound: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
