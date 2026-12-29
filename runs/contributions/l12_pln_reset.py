"""R-HSA-5617182. Complete the existing PKA Ser16 cycle on PLN
monomers. PMC6699925 mouse atrial evidence supports PPP1R3A-dependent
PP1 localization and reduced PLN Ser16 phosphorylation. Transfer to
an optional human atrial cohort. Select mobile PPP1CA as the PP1c
representative without inferring catalytic isoform specificity.

Compare SERCA uptake and free PP1 at equal PKA drive with varying
PPP1R3A. Count one catalytic subunit per targeted complex. One
pSer16 equivalent returns to soluble phosphate per recovered PLN.
Marked pentamers must release subunits via l01_dmpk first.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import modified
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_serca import monomer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SrTargeting(BAF45Binding):
    source = "Assume one PP1 per SR targeting unit, 1/(U T) capture and 2 T residence."


class Ser16Reset(Component):
    source = (
        "Match l03_pkig 0.25/T unit PKA and ATP transfer hazard at "
        "one active PP1 unit. Buffer water and retain phosphatase."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(0.25 / (U * T), nonnegative=True)
    restore = cycle(rate=rate * enzyme * substrate, publish_extent=True,
                    per_cycle=[move(1, substrate, inhibitor), form(1, pi)])


target = cell.stock(cytosol, "sr_ppp1r3a", U)
enzyme = cell.stock(cytosol, "sr_ppp1r3a_ppp1ca", U)
parts: tuple[Component, ...] = (
    SrTargeting(scaffold=target, partner=ppp1ca, assembled=enzyme),
    Ser16Reset(enzyme=enzyme, substrate=modified, inhibitor=monomer, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {target: 0 * U, enzyme: 0 * U}
