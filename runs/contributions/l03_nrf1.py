"""R-HSA-1592242. Wu et al. Cell 1999 S009286740080611X
report nuclear respiratory factor induction in muscle cells.
Model conditional induction of NRF1 Q16656. No NFE2L1 linkage.
Count one coactivator on a promoter already bearing permissive
DNA-binding partners. No direct DNA binding by PPARGC1A implied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_mterf1 import TerminationExpression
from runs.contributions.l03_tfam_promoter import nrf1
from runs.contributions.l10_pgc1a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NrfInduction(TerminationExpression):
    source = (
        "Select the 2P coactivator as for TFAM. Borrow MTERF1 "
        "unit rates and assign one T to nuclear entry of monomers."
    )


class NrfPairing(Component):
    source = (
        "Assume stable nuclear dimers and pairwise encounters. "
        "At one U of monomers consume one U/T before free dimer "
        "loss and sequestration at respiratory promoters."
    )
    single: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=association * single * single,
                 per_cycle=[spend(2, single), form(1, pair)], publish_extent=True)


locus = cell.stock(nucleus, "nrf1_promoter", U)
bound = cell.stock(nucleus, "nrf1_promoter_pgc1a", U)
single = cell.stock(nucleus, "nrf1_monomer", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "nrf1_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    NrfInduction(factor=product, locus=locus, bound=bound, message=message,
                 precursor=precursor, active=single),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_nrf1"),
    tr.MessageDecay(message=message, inactive=inactive).named("nrf1_decay"),
    NrfPairing(single=single, pair=nrf1),
)
# Count two monomers per free or promoter-bound dimer. Compare
# TFAM and ATP5B occupancy at fixed coactivator and accessible loci.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, single, message, inactive, engaged, precursor)
}
