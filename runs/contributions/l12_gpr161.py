"""Q8N6U8. PMID 38326651 supports constitutive Gs coupling, without
requiring Gs to account for all downstream Hedgehog effects. PMID
40384633 supports SMO-dependent ciliary removal toward recycling
endosomes. Treat cytosolic Gs as rapidly sampling the ciliary base.
Use bulk cAMP only, without resolving local PKA anchoring or GLI.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_arl6 as coat
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CiliaryWithdrawal(Component):
    source = (
        "Assume beta-arrestin and IFT-B permissive with a 1 U SMO "
        "half-response. Borrow l01_arl6 single cargo capture and "
        "passage scales. Capture terminates signaling. Lump endosome "
        "arrival with coat return. Borrow beta1 exchange at 1/T for "
        "unit Gs and GTP. Existing Gs cycle and cyclase handle output."
    )
    receptor: Stock = reads_amount(U)
    smo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    coat_pool: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(switch, capacity=limit * switch, grant=proportional)
    # doi:10.1371/journal.pbio.3002685, vertebrate cilia. Take the
    # supplied SMO pulse as activated and already GRK-phosphorylated.
    # Assume one rapidly exchanging PKA-C alpha per receptor with
    # PKIG-like association and release. Bound catalytic subunits no
    # longer contribute to cytosolic substrate phosphorylation.
    association = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    inhibit = cycle(rate=association * smo * catalytic,
                    per_cycle=[move(1, smo, occupied), spend(1, catalytic)], publish_extent=True)
    detach = cycle(rate=off * occupied, per_cycle=[move(1, occupied, smo), form(1, catalytic)])
    # Assume PKA engagement leaves GPR161 export competence intact.
    _total = smo + occupied
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    signal = cycle(rate=exchange * receptor * gs * donor,
                   per_cycle=[move(1, gs, alpha), form(1, partners), move(1, donor, released)],
                   publish_extent=True)
    # The borrowed loading scale is per U of one partner. Three partners meet here, so the
    # switch enters relative to 1 U. That reference amount is an assumption, replaceable.
    capture = cycle(rate=coat.route.loading * coat_pool * receptor * (switch / (1 * U)) * _total / (1 * U + _total),
                    per_cycle=[spend(1, coat_pool), spend(1, switch), move(1, receptor, coated)])
    export = cycle(rate=coat.route.passage * coated,
                   per_cycle=[move(1, coated, returned), form(1, basal), form(1, inactive), form(1, pi)],
                   publish_extent=True)


receptor = cell.stock(coat.cilium, "signaling_gpr161", U)
smo = cell.stock(coat.cilium, "export_permissive_smo", U)
occupied = cell.stock(coat.cilium, "phospho_smo_pka_alpha", U)
coated = cell.stock(coat.cilium, "arl6_gtp_bbsome_gpr161", U)
returned = cell.stock(cytosol, "recycling_gpr161", U)
parts: tuple[Component, ...] = (
    CiliaryWithdrawal(receptor=receptor, smo=smo, occupied=occupied, catalytic=pka,
                      coat_pool=coat.inside, switch=coat.switch,
                      coated=coated, basal=coat.waiting, returned=returned, inactive=coat.inactive,
                      pi=coat.phosphate_c, gs=trimer, alpha=active, partners=partner,
                      donor=gtp, released=gdp),
)
# Count occupied in both SMO and PKA alpha. Vary association at equal
# SMO to distinguish PKA sequestration from the change in cAMP supply.
# At matched Gs compare cAMP and SSTR3 exit across ciliary SMO pulses.
# Count coated once each in GPR161, BBSome and ARL6:GTP balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, smo, occupied, coated, returned)}
