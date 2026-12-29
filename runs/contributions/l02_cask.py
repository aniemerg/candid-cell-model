"""Optional neuronal NRXN1-beta pulse before trans contact.

O14936, PMID 18423203. ATP Km 748.7 µM for NRXN1 phosphorylation,
563 µM for autophosphorylation. Use only the substrate assay shape.
Mg-independent kinase, effective availability of free ATP folded into
an illustrative half scale of 1 U. No concentration conversion or
claim that the CASK:Mint1 complex reproduces the purified kinetics.
Assume its CASK PDZ site can recruit a compatible neurexin tail.

Only free receptors enter this comparison. PMC2896269 Fig 2 supports
NLG1 recognition. Assume unchanged recognition after phosphorylation.
Both forms compete with NRXN2. Bound core is unavailable to LIN7.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_nrxn2 import TransContact, sites
from runs.contributions.l08_lin7b import core
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurexinKinase(Component):
    source = (
        "Borrow LIN7 recruitment rates and allow one catalytic event "
        "per T at ATP saturation per occupied core. One representative "
        "serine per tail, H+ buffered. Fixed core pulse as in l08_lin7b."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    receptors = share(substrate, capacity=limit * substrate, grant=proportional)
    contacts = share(ligand, capacity=limit * ligand, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, enzyme)])
    dissociate = cycle(rate=release * bound,
                       per_cycle=[move(1, bound, substrate), form(1, enzyme)])
    modify = cycle(rate=turnover * bound * atp / (half + atp),
                   per_cycle=[move(1, bound, product), form(1, enzyme), move(1, atp, adp)],
                   publish_extent=True)


free, bound, marked, contact, phospho_contact = (
    cell.stock(cytosol, "nrxn1_beta_" + state, U)
    for state in ("surface", "cask_mint1", "phospho", "nlgn1", "phospho_nlgn1")
)
parts: tuple[Component, ...] = (
    NeurexinKinase(enzyme=core, substrate=free, bound=bound, product=marked,
                   ligand=sites, atp=atp_c, adp=adp_c),
    TransContact(receptor=free, sites=sites, occupied=contact).named("nrxn1_contact"),
    TransContact(receptor=marked, sites=sites, occupied=phospho_contact).named("phospho_nrxn1_contact"),
    # l01_nlgn1_dlg4 retains PSD-95 on both NLGN1 contact states.
    Access(pool=contact).named("nrxn1_beta_nlgn1_access"),
    Access(pool=phospho_contact).named("nrxn1_beta_phospho_nlgn1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, marked, contact, phospho_contact)}
