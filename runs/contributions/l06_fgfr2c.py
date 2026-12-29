"""Follow ESRP-dependent IIIc output through the early FGF2 response."""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, spend, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l04_esrp1 import message_c
from runs.contributions.l05_hpse import fgf2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_flt1 import free, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Fgfr2c(Component):
    source = (
        "UniProt P21802, RHEA:10596, PMC2423162 FGFR2 PLC-gamma docking. "
        "Assume permissive surface heparan sulfate, two ligand-loaded chains "
        "per dimer, one representative docking phosphorylation and one PLCG1 "
        "per encounter. Buffer activation-loop state and protons. Borrow "
        "l01_pdgfrb kinase scales, assume encounter constants 1/(U T) "
        "and off rates 1/T. Neglect internalization during this pulse."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U*T), nonnegative=True)
    pair = parameter(0.5 / (U*T), nonnegative=True)  # unordered pairs
    off = parameter(1 / T, nonnegative=True)
    kinase = parameter(1 / (U*T), nonnegative=True)
    bind = cycle(rate=capture * ligand * receptor, per_cycle=[move(1, receptor, loaded), spend(1, ligand)])
    release = cycle(rate=off * loaded, per_cycle=[move(1, loaded, receptor), form(1, ligand)])
    assemble = cycle(rate=pair * loaded * loaded, per_cycle=[spend(2, loaded), form(1, dimer)])
    prime = cycle(rate=kinase * dimer * atp, per_cycle=[move(1, dimer, marked), move(1, atp, adp)])
    dock = cycle(rate=capture * marked * plc, per_cycle=[move(1, marked, bound), spend(1, plc)])
    undock = cycle(rate=off * bound, per_cycle=[move(1, bound, marked), form(1, plc)])
    transfer = cycle(rate=kinase * bound * atp,
                     per_cycle=[move(1, bound, marked), move(1, atp, adp), form(1, activated)],
                     publish_extent=True)


class CarrierDelivery(Component):
    source = (
        "Assume 1 T mean unassisted delivery of Golgi-derived FGFR2c "
        "carriers to the surface, standing for routes other than the "
        "KIF16B:Rab14 motor of l02_rab14_kif16b (PMID 21238925). It "
        "keeps the earlier direct delivery to within one T."
    )
    carrier: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    arrive = flow(source=carrier, target=surface, rate=rate * carrier, publish_total=True)


engaged, receptor, loaded, dimer, marked, bound, carrier = stocks = tuple(
    cell.stock(cytosol, "fgfr2c_" + name, U)
    for name in ("ribosomes", "surface", "fgf2", "dimer", "marked", "plcg1", "golgi_carrier")
)
parts: tuple[Component, ...] = (
    # Completion includes effective ER passage to a Golgi-derived
    # carrier. Surface arrival is CarrierDelivery or the motor route.
    tr.Translation(message=message_c, free=tr.free, engaged=engaged, product=carrier).named("translate_fgfr2c"),
    CarrierDelivery(carrier=carrier, surface=receptor).named("fgfr2c_carrier_delivery"),
    Access(pool=carrier).named("fgfr2c_carrier_access"),
    degradation(receptor, 0.05/T, source="Assume 20 T mean free receptor lifetime."),
    Access(pool=receptor).named("fgfr2c_access"),
    Access(pool=loaded).named("fgfr2c_loaded_access"),
    Access(pool=bound).named("fgfr2c_bound_access"),
    Fgfr2c(receptor=receptor, ligand=fgf2, loaded=loaded, dimer=dimer, marked=marked,
           bound=bound, plc=free, activated=product, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
