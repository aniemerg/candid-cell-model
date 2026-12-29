"""R-HSA-174657, the regulator. Hepatic lipase (LIPC, P11150) held
on surface heparan sulfate bridges remnants to the LDL receptor.

l11_remnant already binds an apoE-bearing remnant to LDLR and takes
the complex in. This adds the lipase the event lists as regulation.
PMID 8175774 (rat McA-RH7777 hepatoma cells secreting human hepatic
lipase): about half of the secreted lipase stayed on cell-surface
heparan sulfate proteoglycan, binding and uptake of beta-VLDL and
chylomicron remnants rose about 3-fold, lipase added from medium did
the same for untransfected cells, and heparinase or chlorate
removed the gain. PMID 9395455 (same cells, HDL): a catalytically
inactive lipase kept nearly all of the effect, so the bridge is
coded with no lipolysis. PMID 19805913 (mouse): syndecan-1 is the
main hepatocyte proteoglycan for clearing these particles, which is
why the existing surface_hs_sdc1 carries the lipase here.

Free lipase docks one-to-one on syndecan-1. A docked pair catches
an outside remnant, and the held particle either falls off again or
meets a free LDLR and becomes the same remnant:LDLR complex that
l11_remnant coats and internalizes. The docked pair is handed back
at that step, lipase and proteoglycan retained. Without lipase or
without syndecan-1 the route is off and only the direct encounter
of l11_remnant remains.

Seen elsewhere: surface LDLR falls faster, so LDL uptake and PCSK9
routing in l08_ldlr get fewer receptors, LDLRAP1 demand and
endosomal remnant cargo rise, APOBR finds fewer outside particles,
and syndecan-1 held by lipase is unavailable to its matrix and FGF2
contacts. At equal remnant pulse vary free lipase and compare
endosomal remnant cargo and surface LDLR.

Counts: lipase is free + docked + held. Syndecan-1 gains the docked
and held states. A remnant is outside, held, on LDLR, coated or
delivered. One LDLR per complex as in l11_remnant.

Measured: the about 3-fold gain, surface retention on proteoglycan
and independence of catalysis (the last for HDL, borrowed for
remnants). Assumed: LDLR as the accepting receptor, since neither
paper separates it from LRP, the one-to-one counts and every rate.
Rates are set so the bridged route adds about twice the direct
1/(U T) encounter at 1 U docked lipase and 1 U LDLR, the measured
ratio at an unmeasured occupancy. Hepatocyte LIPC half-lives of
104.786 and 98.825 h (PMID 29449567 Data 2 row 7127) have no hours
to T mapping and set nothing. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_sdc1 import surface as proteoglycan
from runs.contributions.l06_apobr import outside
from runs.contributions.l08_ldlr import surface as receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_remnant import bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipaseBridge(Component):
    source = (
        "P11150. PMID 8175774 for proteoglycan-held lipase raising "
        "remnant binding about 3-fold, PMID 9395455 for no need of "
        "catalysis. Assumed: 1/(U T) docking with 2 T residence as "
        "for other syndecan-1 contacts, 4/(U T) capture, 1/T escape "
        "and 1/(U T) handoff to LDLR, so half of the held particles "
        "reach a receptor at 1 U LDLR. Lipase and syndecan-1 are "
        "retained. Outside remnant, syndecan-1 and LDLR policies "
        "stay with their owners."
    )
    lipase: Stock = reads_amount(U)
    proteoglycan: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    capture = parameter(4 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * lipase * proteoglycan,
                 per_cycle=[spend(1, lipase), spend(1, proteoglycan), form(1, docked)])
    undock = cycle(rate=undocking * docked,
                   per_cycle=[spend(1, docked), form(1, lipase), form(1, proteoglycan)])
    catch = cycle(rate=capture * remnant * docked,
                  per_cycle=[spend(1, remnant), spend(1, docked), form(1, held)],
                  publish_extent=True)
    drop = cycle(rate=escape * held,
                 per_cycle=[spend(1, held), form(1, remnant), form(1, docked)])
    deliver = cycle(rate=handoff * held * receptor,
                    per_cycle=[spend(1, held), spend(1, receptor), form(1, complex_),
                               form(1, docked)],
                    publish_extent=True)


# Secreted lipase near the sinusoidal surface, indexed against the cell.
lipase = cell.stock(cytosol, "sinusoidal_free_lipc", U)
docked = cell.stock(cytosol, "sdc1_hs_lipc", U)
held = cell.stock(cytosol, "sdc1_hs_lipc_apoe_remnant", U)
parts: tuple[Component, ...] = (
    LipaseBridge(lipase=lipase, proteoglycan=proteoglycan, docked=docked, remnant=outside,
                 held=held, receptor=receptor, complex_=bound).named("l08b_lipc_remnant_bridge"),
    Access(pool=lipase).named("l08b_free_lipc_access"),
    # Undocking, the catch, the handoff and the retinyl-ester capture in
    # l08b_hspg_remnant_retinyl all draw the docked lipase. It had no
    # allocation policy; its one policy belongs here with its declaration.
    Access(pool=docked).named("l08b_docked_lipc_access"),
    synthesis(lipase, 0 * U / T, source="Optional secreted cohort, no LIPC message modeled."),
    degradation(lipase, 0.1 / T, source="Assume a 10 T lifetime for free lipase. Docked forms protected."),
)
start: dict[Stock, Quantity] = {lipase: 0 * U, docked: 0 * U, held: 0 * U}
