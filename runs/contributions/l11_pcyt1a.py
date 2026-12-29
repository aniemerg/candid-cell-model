"""Join SMPD3 and choline kinase to CEPT1 through membrane-bound CCTα.

Compare CDP-choline formation during ERN1-dependent XBP1s production
at fixed phosphocholine and CTP. Count one choline headgroup per PC
or CDP-choline and one PPi released at activation. Follow DAG demand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_chkb import phosphocholine
from runs.contributions.l11_ern1 import product as xbp1s
from runs.contributions.l12_cept1 import cdp_choline
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CholineActivation(Component):
    source = (
        "P49585 RHEA:18997. PMC2172532 NIH-3T3 assays support higher "
        "CCT activity with XBP1s. Assume this indirect effect favors "
        "membrane recruitment, lumping nuclear exchange and intermediate "
        "regulators. No direct binding implied. Assume basal 0.5/T "
        "recruitment and release with up to 50% recruitment gain at "
        "saturating XBP1s. Borrow unit turnover at unit inputs from "
        "phosphoethanolamine activation, Mg and H+ buffered."
    )
    pool: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    gain = parameter(0.5, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)
    # Common headgroup ceiling for PHOSPHO1 and both CCTs, as for phosphoethanolamine.
    heads = share(head, capacity=limit * head, grant=proportional)
    recruit = flow(source=pool, target=membrane,
                   rate=exchange * pool * (1 + gain * signal / (1 * U + signal)))
    detach = flow(source=membrane, target=pool, rate=exchange * membrane)
    activate = cycle(rate=activity * membrane * head * donor,
                     per_cycle=[move(1, head, product), spend(1, donor), form(1, released)], publish_extent=True)


pool = cell.stock(cytosol, "mobile_pcyt1a_dimer", U)
active = cell.stock(cytosol, "er_active_pcyt1a_dimer", U)
parts: tuple[Component, ...] = (
    CholineActivation(pool=pool, membrane=active, signal=xbp1s, head=phosphocholine,
                      donor=ctp, product=cdp_choline, released=ppi),
    synthesis(pool, 0.05 * U / T, source="Assume 0.5 U mobile and 0.5 U recruited at basal steady state."),
    degradation(pool, 0.1 / T, source="Assume 10 T free lifetime, protected while membrane-associated."),
)
start: dict[Stock, Quantity] = {pool: 0.5 * U, active: 0.5 * U}
