"""MAR01726 RHEA:43765. Q9Y2P5 activation competes for free
CDCA with sulfation and glucuronidation. Mirror l06_baat lithocholate
accounting for C24 reconjugation. Assume rapid access to BAAT and
return of CoA to the cytosolic side, keeping this ester distinct
from peroxisome-generated cheno. J Lipid Res S0022-2275(20)30679-9
discusses unresolved transport. No specific transporter inferred.
Count one ATP to AMP plus PPi per activation. Track one glycine
and C24 in each shared GCDCA. Free plus held BAAT is conserved
during transfer. Bound enzyme cannot process other bile acids.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l06_baat as ba
from runs.contributions.l06_cdca import cdca
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReturningBileConjugation(Component):
    source = (
        "Q14032 PMID 17256745. Assume effective commitment without "
        "assigning binding order. Borrow 1 U half scales and 1/T "
        "residence from the taurine branch. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    capture = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * ester / (1 * U + ester) * gly / (1 * U + gly),
                 per_cycle=[spend(1, ester), spend(1, gly), spend(1, enzyme), form(1, held)])
    finish = cycle(rate=transfer * held,
                   per_cycle=[spend(1, held), form(1, product), form(1, free), form(1, enzyme)],
                   publish_extent=True)


ester = cell.stock(cytosol, "chenodeoxycholoyl_coa", U)
held = cell.stock(ba.peroxisome, "baat_returning_cdca_glycine", U)
parts: tuple[Component, ...] = (
    ba.BileAcidLigase(ligase=ba.ligase, bile=cdca, carrier=ba.free_coa, ester=ester,
                      donor=ba.atp_c, spent=ba.amp, phosphate=ba.ppi).named("slc27a5_cdca"),
    ReturningBileConjugation(enzyme=ba.active, ester=ester, gly=ba.gly, held=held,
                             product=ba.gcdca, free=ba.free_coa),
)
start: dict[Stock, Quantity] = {ester: 0 * U, held: 0 * U}
