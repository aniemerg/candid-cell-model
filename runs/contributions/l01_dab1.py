"""An optional neuronal receptor pulse competes with adhesion Cas for Crk.

Count one receptor site in docked, phospho and occupied. Add free DAB1
to these three for DAB1 conservation and occupied to mobile Crk + Cas-bound
Crk. End the pulse before irreversible DAB1 clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_cas import crk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReelinAdaptor(Component):
    source = (
        "O75553 Reactome 430993. PMID 15110774 and PMC2612505 neuronal "
        "work support phosphotyrosine-dependent Crk recruitment. Use "
        "one representative site and one ATP, ignore additional sites. "
        "Assume maintained receptor clustering and kinase activity. "
        "Binding and phosphorylation each take 1 T at unit inputs. "
        "Borrow Cas 2 T adaptor residence. Allow twice unit recruitment "
        "for joint demand. No CrkL compensation in this cohort."
    )
    sites: Stock = reads_amount(U)
    dab: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(adaptor, capacity=limit * adaptor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * sites * dab,
                 per_cycle=[spend(1, sites), spend(1, dab), form(1, docked)])
    modify = cycle(rate=transfer * kinase * docked * atp,
                   per_cycle=[spend(1, docked), spend(1, atp), form(1, phospho), form(1, adp)])
    recruit = cycle(rate=binding * phospho * adaptor,
                    per_cycle=[spend(1, phospho), spend(1, adaptor), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, phospho), form(1, adaptor)])


sites = cell.stock(cytosol, "reelin_engaged_sites", U)
dab = cell.stock(cytosol, "mobile_dab1", U)
docked = cell.stock(cytosol, "receptor_dab1", U)
phospho = cell.stock(cytosol, "receptor_phospho_dab1", U)
occupied = cell.stock(cytosol, "receptor_phospho_dab1_crk", U)
kinase = cell.stock(cytosol, "reelin_active_sfk", U)
signal = ReelinAdaptor(sites=sites, dab=dab, docked=docked, kinase=kinase, atp=atp_c,
                       adp=adp_c, phospho=phospho, adaptor=crk, occupied=occupied)
parts: tuple[Component, ...] = (
    signal,
    synthesis(kinase, 0.05 * U / T, source="Assume local active kinase delivery balancing 1 U."),
    degradation(kinase, 0.05 / T, source="Assume slow lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    sites: 0 * U, dab: 1 * U, docked: 0 * U, phospho: 0 * U, occupied: 0 * U, kinase: 1 * U,
}
